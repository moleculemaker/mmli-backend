import glob
import sys
import traceback

from typing import Optional

from kubernetes import watch, client, config as kubeconfig
from kubernetes.client.rest import ApiException
import os
import yaml
import json
from jinja2 import Template, Environment, BaseLoader
import uuid

import time
import threading

from minio import Minio
from requests import HTTPError
from sqlmodel import Session

from config import app_config, get_logger, RELEASE_NAME, STATUS_OK, STATUS_ERROR, DEBUG, MINIO_SERVER, MINIO_ACCESS_KEY, \
    MINIO_SECRET_KEY, SQLALCHEMY_DATABASE_URL
from models.enums import JobStatus, JobType, JobTypes, ExampleJobTypes
from models.sqlmodel.db import get_session, engine
from models.sqlmodel.models import Job
import sqlalchemy as db

from services.email_service import EmailService, MailServerUnavailable

log = get_logger(__name__)

# Initialize your environment
env = Environment(loader=BaseLoader())

# Register the to_json filter
env.filters['to_json'] = json.dumps

## Load Kubernetes cluster config. Unhandled exception if not in Kubernetes environment.
try:
    kubeconfig.load_incluster_config()
    log.info('Successfully loaded in-cluster config!')
except Exception as e1:
    try:
        config_file_path = app_config['kubernetes_jobs']['defaults']['kubeconfig']
        log.info('In-cluster config failed: Falling back to provided kubeconfig path: ' + config_file_path)
        kubeconfig.load_kube_config(config_file=config_file_path)
    except Exception as e2:
        log.fatal('Failed to get any cluster config: ', e2)
        sys.exit(1)
#configuration = client.Configuration()
#api_batch_v1 = client.BatchV1Api(client.ApiClient(configuration))
#api_v1 = client.CoreV1Api(client.ApiClient(configuration))
api_batch_v1 = client.BatchV1Api()
api_v1 = client.CoreV1Api()

# watched_namespaces = ["test"]
# for namespace in watched_namespaces:
#    count = 10
#    w = watch.Watch()
#    for event in w.stream(custom.list_namespaced_custom_object,
#                          group=CRD_GROUP_NAME,
#                          version=CRD_VERSION_V1,
#                          namespace=namespace,
#                          plural=CRD_USERAPPS_PLURAL,
#                          _request_timeout=60):
#        print("Event: %s %s" % (event['type'], event['object']['metadata']['name']))
#        count -= 1
#        time.sleep(10)
#        if not count:
#            w.stop()


def download_remote_directory_from_minio(remote_path: str, bucket_name: str, target_directory: str = ''):
    minio = Minio(
        MINIO_SERVER,
        access_key=MINIO_ACCESS_KEY,
        secret_key=MINIO_SECRET_KEY,
        secure=False
    )

    log.info(f'Recursively downloading {remote_path}...')
    for item in minio.list_objects(bucket_name, prefix=remote_path, recursive=True):
        log.info(f'Downloading {item.object_name} to {target_directory}...')
        minio.fget_object(bucket_name, item.object_name, os.path.join(target_directory, item.object_name))


# Upload a local directory recursively to MinIO
def upload_local_directory_to_minio(local_path: str, bucket_name: str, minio_prefix: str = ""):
    if not os.path.isdir(local_path):
        log.warning('Not a directory: ' + local_path)
        return False

    minioClient = Minio(
        MINIO_SERVER,
        access_key=MINIO_ACCESS_KEY,
        secret_key=MINIO_SECRET_KEY,
        secure=False
    )

    for local_file in glob.glob(local_path + '/**'):
        local_file = local_file.replace(os.sep, "/")
        if not os.path.isfile(local_file):
            dir_name = os.path.basename(local_file)
            sub_prefix = os.path.join(minio_prefix, dir_name) if minio_prefix else dir_name
            upload_local_directory_to_minio(local_file, bucket_name, sub_prefix)
        else:
            file_name = os.path.basename(local_file)
            remote_path = os.path.join(minio_prefix, file_name) if minio_prefix else file_name
            log.info(f'Uploading {local_file} -> {remote_path}...')
            minioClient.fput_object(bucket_name=bucket_name, object_name=remote_path, file_path=local_file)


# The API server ends each watch after this many seconds; run() then re-lists and
# reconciles, which is the recovery pass for any event that was missed.
WATCH_TIMEOUT_SECONDS = 600

# Client-side (connect, read) timeouts for the Kubernetes calls the watcher thread makes.
# timeout_seconds above is only a request to the server: if the connection dies without
# a FIN or RST reaching us, nothing ends the read and the thread blocks forever. That is
# how the watcher stopped on 2026-10-15 and stranded every job at 'queued' for two days.
# The watch's read timeout must outlast WATCH_TIMEOUT_SECONDS, or a quiet but healthy
# stream (no Job changes for ten minutes) is torn down as if it were dead.
WATCH_REQUEST_TIMEOUT = (10, WATCH_TIMEOUT_SECONDS + 60)
KUBE_REQUEST_TIMEOUT = (10, 60)

# How long the watcher may go without making progress before /healthz reports it stuck.
# Two full watch cycles: a healthy watcher records progress at least once per cycle (on
# every reconnect), so missing two means it is blocked somewhere, not merely idle.
WATCHER_STALL_SECONDS = 2 * WATCH_TIMEOUT_SECONDS


def _mail_server_unavailable(exc):
    """True when a send failed before any recipient was involved (see MailServerUnavailable).

    Only that may stop the other jobs' sends. Anything later - a refused recipient, or a
    disconnect after RCPT - could be caused by one job's address, which is unvalidated
    user input; treating it as an outage would let one submitted job switch off
    notifications for every pass until its Kubernetes Job is deleted.
    """
    return isinstance(exc, MailServerUnavailable)


# Every pod of a job we created carries this label (services/templates/job.tpl.yaml).
JOB_POD_LABEL_SELECTOR = 'type=mmli-job'


def _job_container_status(pod):
    """The status of the pod's `job` container, the one that runs the tool, or None.

    `job` is an init container, after `init` (downloads inputs) and before `post-job`
    (uploads outputs); both of those run the mmli-backend image.
    """
    if pod.status is None:
        return None
    for status in (pod.status.init_container_statuses or []) + (pod.status.container_statuses or []):
        if status.name == 'job':
            return status
    return None


def _job_container_started(pod):
    """True once the pod's `job` container is running or has run.

    Until then the pod is waiting: for a node (the single GPU node, usually), for an
    image pull, or for its inputs.
    """
    status = _job_container_status(pod)
    return bool(status is not None and status.state is not None
                and (status.state.running or status.state.terminated))


class KubeEventWatcher:

    # Set when a send finds the mail server unreachable; run() clears it on each pass.
    mail_server_unavailable = False

    def __init__(self):
        self.logger = log
        #self.logger.setLevel('DEBUG')
        self.last_progress = time.monotonic()
        self.last_pod_progress = time.monotonic()
        self.thread = threading.Thread(target=self.run, name='kube-event-watcher', daemon=True)
        self.pod_thread = threading.Thread(target=self.run_pods, name='kube-pod-watcher', daemon=True)
        # Get global instance of the job handler database interface

        self.engine = db.create_engine(SQLALCHEMY_DATABASE_URL.replace('+asyncpg', ''))
        self.connection = engine.connect()
        #self.connection.run_sync(SQLModel.metadata.create_all)
        self.metadata = db.MetaData()
        self.jobs = []

        self.email_service = EmailService()

        self.stream = None
        self.logger.info('Starting KubeWatcher')
        self.thread.start()
        self.pod_thread.start()
        self.logger.info('Started KubeWatcher')

    def send_notification_email(self, job_id, job_type, updated_job, new_phase):
        """Send the completion/failure email for a job, if this phase warrants one.

        Returns True only when an email was handed to the email service on this call.
        It returns False for a phase that is not terminal, a job with no address, a job
        type with nowhere to link to, and a send that raised. It does not always return:
        two `raise ValueError` exits remain, for a jobType label that is not a JobType
        member and for a 'novostoic' label with no subtype branch. Neither is reachable
        from a label the app produces - every enum member is absorbed by the catch-all,
        and the JobType partition in tests/test_notification_email.py fails on a member
        listed in neither set - so the caller treats a raise as a retryable failure
        rather than special-casing it.

        The caller writes job.notified_at on True, so False means "try again on the next
        pass" - which is the whole point of reporting it rather than deciding idempotency
        in here. Note this is NOT "was this job ever notified". It has no memory; the row
        does.
        """
        job_type_name = 'Unknown'
        if job_type in ExampleJobTypes:
            log.debug(f'Skipping notification email for ExampleJobType: {str(job_type)}')
            return False
        if job_type == JobType.ACERETRO:
            aceretro_frontend_url = app_config['aceretro_frontend_url']
            results_url = f'{aceretro_frontend_url}/results/{updated_job.job_id}'
            job_type_name = 'ACERetro'
        elif job_type == JobType.CLEAN:
            clean_frontend_url = app_config['clean_frontend_url']
            results_url = f'{clean_frontend_url}/results/{updated_job.job_id}'
            job_type_name = 'CLEAN'
        elif job_type == JobType.CLEANDB_MEPESM:
            # Note the route shape: '/effect-prediction/result/' - singular 'result', not
            # '/results/'. It mirrors the Angular route registered in CLEANDB-frontend as
            # 'effect-prediction/result/:id' (app-routing.module.ts).
            cleandb_frontend_url = app_config['cleandb_frontend_url']
            results_url = f'{cleandb_frontend_url}/effect-prediction/result/{updated_job.job_id}'
            job_type_name = 'Mutation Effect Prediction'
        elif job_type == JobType.CRISPR_COPIES:
            crispr_copies_frontend_url = app_config['crisprcopies_frontend_url']
            # '/crispr-copies/result/', the only result route in crispr-copies-frontend's
            # app-routing.module.ts. '/results/' loads an empty page there.
            results_url = f'{crispr_copies_frontend_url}/crispr-copies/result/{updated_job.job_id}'
            job_type_name = 'CRISPR-Copies'
        elif job_type == JobType.EZ_SPECIFICITY:
            ezspecificity_frontend_url = app_config['ezspecificity_frontend_url']
            # '/ez-specificity/result/': ezspecificity-frontend registers 'result/:id' only
            # under 'ez-specificity'. A bare '/result/' loads an empty page there.
            results_url = f'{ezspecificity_frontend_url}/ez-specificity/result/{updated_job.job_id}'
            job_type_name = 'EZspecificity'
        elif job_type == JobType.ML_SIMPLEFOLD:
            # Silent because it is the COMPANION half of a cleandb-mepesm submission,
            # NOT because it has no frontend. CLEANDB-frontend's effect-prediction
            # submit handler creates this job and then the MEP job, passing the SAME
            # address to both (effect-prediction.component.ts onSubmit:
            # createSimplefoldJob(..., email) -> createAndRunJob(CleandbMepesm, {email})),
            # and the MEP result page is what renders this job's structure. A branch here
            # would therefore send the user two emails for one submission.
            # A SimpleFold frontend URL appearing is NOT on its own reason to add one:
            # the double-send has to be answered first.
            return False
        elif job_type == JobType.MOLLI:
            molli_frontend_url = app_config['molli_frontend_url']
            results_url = f'{molli_frontend_url}/results/{updated_job.job_id}'
            job_type_name = 'MOLLI'
        elif job_type == JobType.MUTAGENESIS:
            mutagenesis_frontend_url = app_config['mutagenesis_frontend_url']
            # As for crispr-copies: mutagenesis-frontend's only result route is
            # '/mutagenesis/result/'.
            results_url = f'{mutagenesis_frontend_url}/mutagenesis/result/{updated_job.job_id}'
            job_type_name = 'Mutagenesis'
        elif 'novostoic' in job_type:
            novostoic_frontend_url = app_config['novostoic_frontend_url']
            if job_type == JobType.NOVOSTOIC_PATHWAYS:
                results_url = f'{novostoic_frontend_url}/pathway-search/result/{updated_job.job_id}'
                job_type_name = 'novoStoic'
            elif job_type == JobType.NOVOSTOIC_OPTSTOIC:
                results_url = f'{novostoic_frontend_url}/overall-stoichiometry/result/{updated_job.job_id}'
                job_type_name = 'OptStoic'
            elif job_type == JobType.NOVOSTOIC_ENZRANK:
                results_url = f'{novostoic_frontend_url}/enzyme-selection/result/{updated_job.job_id}'
                job_type_name = 'EnzRank'
            elif job_type == JobType.NOVOSTOIC_DGPREDICTOR:
                results_url = f'{novostoic_frontend_url}/thermodynamical-feasibility/result/{updated_job.job_id}'
                job_type_name = 'dGPredictor'
            else:
                raise ValueError(f"Unrecognized novoStoic subjob type {job_type} not in existing Job Types {str(JobTypes)}")
        elif job_type == JobType.OED_CHEMINFO:
            openenzyemdb_frontend_url = app_config['openenzymedb_frontend_url']
            results_url = f'{openenzyemdb_frontend_url}/enzyme-recommendation/result/{updated_job.job_id}'
            job_type_name = 'OpenEnzymeDB - Enzyme Recommendation'
        elif job_type == JobType.REACTIONMINER:
            reactionminer_frontend_url = app_config['reactionminer_frontend_url']
            results_url = f'{reactionminer_frontend_url}/results/{updated_job.job_id}'
            job_type_name = 'ReactionMiner'
        elif job_type == JobType.SOMN:
            somn_frontend_url = app_config['somn_frontend_url']
            results_url = f'{somn_frontend_url}/results/{updated_job.job_id}'
            job_type_name = 'SOMN'

        elif job_type in JobTypes:
            # This is the fall-through, not a list of skips. `JobTypes` is derived
            # from the JobType enum, so EVERY member lands here unless it was given a
            # branch above -- and landing here means NO email, silently. Adding a tool
            # to the enum is therefore not enough: without a branch above it will never
            # notify, and nothing will say so. That is how CLEANDB_MEPESM was missed,
            # on the rationale that it "is very fast"; it is not (a run waits on the
            # single GPU node before it computes), and the frontend offers the user a
            # notification checkbox, so it is handled above now.
            # Exactly six types reach this branch today:
            #   OED_DLKCAT, OED_UNIKP, OED_CATPRED - OED subjobs, fast enough not to
            #     need one. Note OED_CHEMINFO is NOT among them: it has a branch above
            #     and does email, so "OED jobs" is not the right description of this set.
            #   EZSPEC_UNIDOCK, EZSPEC_INFERENCE - intermediary steps of an
            #     ez-specificity run; the parent job is what the user waits on.
            #   CHEMSCRAPER - NOT a deliberate skip. It is this same bug, still open: the
            #     chemscraper frontend submits through POST /chemscraper/jobs, which
            #     builds a real Kubernetes Job this watcher observes, so a user who typed
            #     an address is never notified. Its working email path hangs off
            #     POST /chemscraper/analyze, which is deprecated and which the frontend
            #     does not call. Fixing it needs its own change.
            # ML_SIMPLEFOLD and DEFAULT do NOT reach here - both return earlier.
            # tests/test_notification_email.py partitions every JobType into the ones
            # that notify and the ones that stay silent, and fails on any member listed
            # in neither -- so a tool added to the enum cannot default into silence here
            # without a test going red.
            log.warning(f'Skipping notification email for unconfigured JobType: {job_type}')
            return False

        else:
            raise ValueError(f"Unrecognized job type {job_type} not in existing Job Types {str(JobTypes)}")

        job_id = updated_job.job_id

        # Send email notification about success/failure.
        #
        # Whether this job has already been notified is NOT decided here any more - the
        # caller gates on job.notified_at and records the result. All this reports is
        # whether an email was handed to the email service on this call, so that a
        # failure stays unrecorded and is retried on the next pass.
        if new_phase == JobStatus.COMPLETED and updated_job.email:
            try:
                self.email_service.send_email(
                    updated_job.email,
                    f'''Result for your {job_type_name} Job ({job_id}) is ready''',
                    f'''The result for your {job_type_name} Job is available at {results_url}'''
                )
                return True
            except Exception as e:
                log.error(f'Failed to send email notification on success: {str(e)}')
                self.mail_server_unavailable = self.mail_server_unavailable or _mail_server_unavailable(e)
        elif new_phase == JobStatus.ERROR and updated_job.email:
            try:
                self.email_service.send_email(updated_job.email,
                                              f'''{job_type_name} Job ({job_id}) failed''',
                                              f'''An error occurred in computing the result for your {job_type_name} job.''')
                return True
            except Exception as e:
                log.error(f'Failed to send email notification on failure: {str(e)}')
                self.mail_server_unavailable = self.mail_server_unavailable or _mail_server_unavailable(e)

        return False

    @staticmethod
    def _derive_phase(job_object):
        """Map a Kubernetes Job's current status onto a JobStatus.

        Terminal state is read from the WHOLE condition list, not conditions[0]: the Job
        controller appends conditions in an order that varies by cluster version, and
        'SuccessCriteriaMet' only exists on newer clusters - every successful Job gets
        'Complete'. Matching a single type at a fixed index silently misses completions,
        and a missed completion is permanent (the watch never replays old events), which
        strands the job at whatever phase it last had. The succeeded/failed counters are a
        last-resort fallback for the same reason.

        An unfinished Job is 'queued', never 'processing': it reads the same while its pod
        waits for a node as while it computes. run_pods() makes that move, from the pod.
        """
        status = job_object.status
        if status is None:
            return JobStatus.QUEUED

        met = {c.type for c in (status.conditions or []) if c.status == 'True'}
        if met & {'Complete', 'SuccessCriteriaMet'}:
            return JobStatus.COMPLETED
        if met & {'Failed', 'FailureTarget'}:
            return JobStatus.ERROR

        completions = (job_object.spec.completions if job_object.spec else None) or 1
        if status.succeeded is not None and status.succeeded >= completions:
            return JobStatus.COMPLETED
        # We always create Jobs with backoffLimit=0, so a single failed pod is terminal
        if status.failed is not None and status.failed > 0:
            return JobStatus.ERROR

        return JobStatus.QUEUED

    def _reconcile_job_phase(self, job_object, ignored_namespaces, required_labels):
        """Derive a job's phase from its current k8s status and persist it.

        Shared by the live watch-event loop and the on-(re)connect reconciliation pass.
        The watch stream only delivers events NEWER than the listed resourceVersion, so a
        job that reached a terminal state while the watcher was down or mid-reconnect would
        otherwise be stuck at its last-seen phase (e.g. 'processing') forever. The DB write
        is guarded on an actual phase change. The notification email is guarded
        separately, on job.notified_at, so reconciling an already-notified job will not
        re-send while a job whose email has not gone out yet is still retried.
        """
        if job_object.metadata.namespace in ignored_namespaces:
            return
        labels = job_object.metadata.labels
        if labels is None or any(x not in labels for x in required_labels):
            return
        # jobId/jobType are separate from required_labels; a job tagged type=mmli-job but
        # missing these can't be mapped to a DB row, so skip it (don't raise).
        job_id = labels.get('jobId')
        job_type = labels.get('jobType')
        if not job_id or not job_type:
            return

        new_phase = self._derive_phase(job_object)

        with Session(self.engine) as session:
            updated_job = session.get(Job, job_id)
            if updated_job is None:
                self.logger.warning(f'"None" was encountered when fetching Job: {job_id}')
                return

            # 'canceled' is ours, not Kubernetes'. A canceled job's Job object is
            # deleted, and the events that produces derive to 'queued' (no terminal
            # condition is ever set), which would silently resurrect it. Nothing the
            # cluster reports about a job we deliberately stopped is more accurate than
            # the fact that we stopped it.
            if updated_job.phase == JobStatus.CANCELED:
                self.logger.debug(f'Ignoring event for canceled job: {job_id}')
                return

            # The Job cannot see the move to 'processing' (see _derive_phase), so its
            # events and the sweep must not undo the one run_pods() wrote.
            if new_phase == JobStatus.QUEUED and updated_job.phase == JobStatus.PROCESSING:
                new_phase = JobStatus.PROCESSING

            # Record which image actually ran, while the pod still exists to be asked.
            # Retried rather than attempted once: the digest is not readable until the
            # image has been pulled, so the first event for a job usually cannot supply it.
            #
            # Not retried forever, though. The reconcile pass now runs every
            # timeout_seconds (600) rather than only on reconnect, and it lists every Job
            # within ttlSecondsAfterFinished (12h). A job that reached a terminal phase
            # without yielding a digest never will - its pod is gone, and nothing about it
            # will change - so re-reading it costs one list_namespaced_pod call per pass,
            # forever, for a value that cannot arrive. Attempt only while the job is still
            # running, or on the event that carries it INTO a terminal phase: that one is
            # usually the last moment the pod exists, and skipping it would lose the digest
            # for exactly the short jobs whose whole lifecycle fits between two passes.
            phase_changed = updated_job.phase != new_phase
            if updated_job.image_digest is None and (new_phase in (JobStatus.QUEUED, JobStatus.PROCESSING) or phase_changed):
                digest = get_image_digest(job_type, job_id)
                if digest:
                    self.logger.debug(f'Recording image digest for {job_id}: {digest}')
                    updated_job.image_digest = digest
                    session.add(updated_job)
                    session.commit()

            if phase_changed:
                self.logger.debug('Updating job phase: %s -> %s' % (job_id, new_phase))
                updated_job.phase = new_phase
                session.add(updated_job)
                session.commit()
                session.flush()

            # Notification is gated on the row, not on the transition and not on MinIO.
            #
            # On the transition it is bounded but once-only: the phase is committed
            # above, so a send that fails is never reattempted and the mail is lost. On
            # the MinIO marker it is retryable but unbounded, because that gate fails
            # OPEN - a stat_object against a missing bucket is a bodyless 404 that minio
            # 7.1.17 synthesizes as NoSuchKey, indistinguishable from an absent marker,
            # and put_object cannot create the bucket to fix it. The sweep revisits every
            # terminal Job every timeout_seconds (600) for ttlSecondsAfterFinished (12h),
            # so "fails open" cashes out as ~72 copies of the same mail.
            #
            # notified_at is bounded AND retryable, but it is AT-LEAST-ONCE, not
            # exactly-once, and nothing here can be: the send happens before the record
            # of it, in a separate transaction from the phase commit above. If send_email
            # returns and this commit then fails, the except below logs a retry and the
            # next pass sends the same mail again. Send-then-record cannot do better;
            # record-then-send trades this for losing mail instead, which is the failure
            # the transition guard already had. The duplicate window is therefore a
            # database failure in the moment after a successful send, against a 12h
            # window of unbounded duplicates from the marker.
            #
            # Only consulted for a phase that could produce an email. The notifier
            # returns False for everything else, so this changes no outcome - but it is
            # reached on every event and every 600s sweep for as long as notified_at is
            # null, and running the dispatch (which reads app_config keys) for a running
            # job, or for a job nobody asked to be told about, is work with no result.
            #
            # Skipped for the rest of the pass once the mail server has failed to answer:
            # every send would wait out the SMTP timeout in turn, on this thread, delaying
            # every phase update behind it. The jobs stay due and the next pass retries.
            if (updated_job.notified_at is None
                    and new_phase in (JobStatus.COMPLETED, JobStatus.ERROR)
                    and updated_job.email
                    and not self.mail_server_unavailable):
                try:
                    if self.send_notification_email(job_id, job_type, updated_job, new_phase):
                        updated_job.notified_at = int(time.time())
                        session.add(updated_job)
                        session.commit()
                except Exception as e:
                    # Reached by what send_notification_email does not catch itself: a
                    # KeyError from a frontend-url key the dispatch reads unconditionally,
                    # a ValueError for a jobType label outside the enum, or anything the
                    # email service raises outside its own try. Swallowed here rather than
                    # in run()'s per-job handler, which would report "Reconcile skipped a
                    # job" - untrue, since the phase was written. notified_at stays null,
                    # so the next pass tries again.
                    self.logger.error(
                        f'Notification for {job_id} ({job_type} -> {new_phase}) failed; '
                        f'will retry on the next pass: {e}')
                    self.logger.error(traceback.format_exc())

    def run(self):
        # Ignore kube-system namespace
        # TODO: Parameterize this?
        ignored_namespaces = ['kube-system']
        self.logger.info('KubeWatcher watching all namespaces except for: ' + str(ignored_namespaces))

        # TODO: Parameterize this?
        required_labels = {
            'type': 'mmli-job'
        }
        self.logger.info('KubeWatcher looking for required labels: ' + str(required_labels))

        # Let the watch expire on a known cadence instead of running open-ended: each
        # reconnect re-lists and reconciles every Job, so this doubles as the recovery pass
        # for any event we never saw (missed events are never replayed). Completed Jobs live
        # for ttlSecondsAfterFinished (12h), so they are still listed when we catch up.
        # Without this the reconcile pass below only ever runs when the API server drops the
        # stream, so on a healthy connection the recovery path never executes at all.
        timeout_seconds = WATCH_TIMEOUT_SECONDS
        resource_version = ''
        k8s_event_stream = None

        w = watch.Watch()

        while True:
            time.sleep(1)
            self.logger.info('KubeWatcher is connecting...')
            try:
                # List all pods in watched namespace to get resource_version
                namespaced_jobs: client.V1JobList = api_batch_v1.list_namespaced_job(
                    namespace=get_namespace(), _request_timeout=KUBE_REQUEST_TIMEOUT)
                # Progress only once the list succeeds. Recorded on every loop instead, a
                # list that fails on every attempt (an expired credential, say) would
                # keep /healthz green while no phase is ever updated.
                self.last_progress = time.monotonic()
                # Each pass gets one fresh attempt at the mail server.
                self.mail_server_unavailable = False
                resource_version = namespaced_jobs.metadata.resource_version if namespaced_jobs.metadata.resource_version else resource_version

                # Reconcile existing jobs from the current list BEFORE watching. The watch
                # stream only delivers events newer than resource_version, so any job that
                # reached a terminal state while the watcher was down or mid-reconnect would
                # otherwise never be updated (stuck at 'processing'). This catches them up.
                for existing_job in (namespaced_jobs.items or []):
                    # Isolate per-job failures: one malformed job must never break the watch
                    # loop (otherwise the except below would reconnect → re-reconcile → loop
                    # forever, and no live events would ever be processed).
                    try:
                        self._reconcile_job_phase(existing_job, ignored_namespaces, required_labels)
                    except Exception as e:
                        self.logger.error(f'Reconcile skipped a job due to error: {e}')
                        self.logger.error(traceback.format_exc())
                    self.last_progress = time.monotonic()

                # Then, watch for new events using the most recent resource_version
                # Resource version is used to keep track of stream progress (in case of resume/retry)
                k8s_event_stream = w.stream(func=api_batch_v1.list_namespaced_job,
                                            namespace=get_namespace(),
                                            resource_version=resource_version,
                                            timeout_seconds=timeout_seconds,
                                            _request_timeout=WATCH_REQUEST_TIMEOUT)

                self.logger.info('KubeWatcher connected!')

                # Parse events in the stream for Pod phase updates
                for event in k8s_event_stream:
                    resource_version = event['object'].metadata.resource_version
                    # Isolate per-event failures for the same reason as the reconcile pass
                    # above: dropping the stream costs us every Job transition that happens
                    # before we are watching again, and those events are never replayed.
                    try:
                        self._reconcile_job_phase(event['object'], ignored_namespaces, required_labels)
                    except Exception as e:
                        self.logger.error(f'Skipped a Job event due to error: {e}')
                        self.logger.error(traceback.format_exc())
                    self.last_progress = time.monotonic()

            except (ApiException, HTTPError) as e:
                self.logger.error('HTTPError encountered - KubeWatcher reconnecting to Kube API: %s' % str(e))
                if k8s_event_stream:
                    k8s_event_stream.close()
                k8s_event_stream = None
                # requests' HTTPError has no .status - reading it unguarded raises inside this
                # handler, which escapes run() and kills the watcher thread for good. Nothing
                # checks is_alive() afterwards, so every job then stays at its last phase.
                if getattr(e, 'status', None) == 410:
                    # Resource too old
                    resource_version = ''
                    self.logger.warning("Resource too old (410) - reconnecting: " + str(e))
                time.sleep(2)
                continue
            except Exception as e:
                self.logger.error('Unknown exception - KubeWatcher reconnecting to Kube API: %s' % str(e))
                self.logger.error(traceback.format_exc())
                if k8s_event_stream:
                    k8s_event_stream.close()
                k8s_event_stream = None
                time.sleep(2)
                continue

    def _reconcile_pod(self, pod):
        """Move a job from 'queued' to 'processing' once its `job` container has started.

        Only that one move. Everything else stays with the Job watch, and the update is
        conditional on 'queued' in the database rather than read-then-write, because the
        two watches run on separate threads: a pod event that arrives after the Job watch
        wrote 'completed' or 'error', or after a cancel, must not reopen the job.
        """
        job_id = (pod.metadata.labels or {}).get('jobId')
        if not job_id or not _job_container_started(pod):
            return
        with Session(self.engine) as session:
            result = session.execute(
                db.update(Job)
                .where(Job.job_id == job_id, Job.phase == JobStatus.QUEUED)
                .values(phase=JobStatus.PROCESSING))
            session.commit()
        if result.rowcount:
            self.logger.debug(f'Updating job phase: {job_id} -> {JobStatus.PROCESSING}')

    def run_pods(self):
        """Watch job pods, so a job reports 'processing' when its container starts.

        A second watch because nothing on the Job changes at that moment (see
        _derive_phase). Same shape as run(): list and reconcile every pod, then watch
        from the list's resourceVersion until the server ends the watch, then again.
        The list is the recovery pass for any event missed while reconnecting.
        """
        k8s_event_stream = None
        w = watch.Watch()

        while True:
            time.sleep(1)
            try:
                pods = api_v1.list_namespaced_pod(
                    namespace=get_namespace(), label_selector=JOB_POD_LABEL_SELECTOR,
                    _request_timeout=KUBE_REQUEST_TIMEOUT)
                self.last_pod_progress = time.monotonic()
                for pod in (pods.items or []):
                    self._reconcile_pod_isolated(pod)

                k8s_event_stream = w.stream(func=api_v1.list_namespaced_pod,
                                            namespace=get_namespace(),
                                            label_selector=JOB_POD_LABEL_SELECTOR,
                                            resource_version=pods.metadata.resource_version,
                                            timeout_seconds=WATCH_TIMEOUT_SECONDS,
                                            _request_timeout=WATCH_REQUEST_TIMEOUT)
                for event in k8s_event_stream:
                    self._reconcile_pod_isolated(event['object'])
            except Exception as e:
                # No resourceVersion carries over: each pass lists afresh, so an expired
                # one (410) needs no handling of its own.
                self.logger.error('KubeWatcher reconnecting its pod watch to Kube API: %s' % str(e))
                self.logger.error(traceback.format_exc())
                if k8s_event_stream:
                    k8s_event_stream.close()
                k8s_event_stream = None
                time.sleep(2)

    def _reconcile_pod_isolated(self, pod):
        # One bad pod must not drop the watch, as in run().
        try:
            self._reconcile_pod(pod)
        except Exception as e:
            self.logger.error(f'Skipped a pod event due to error: {e}')
            self.logger.error(traceback.format_exc())
        self.last_pod_progress = time.monotonic()

    def is_alive(self):
        return bool(self.thread and self.thread.is_alive()
                    and self.pod_thread and self.pod_thread.is_alive())

    def is_healthy(self):
        """True while the watcher thread is running AND still making progress.

        is_alive() alone cannot see the failure that matters most: a thread blocked on a
        read that never returns is alive. Progress is recorded on every reconnect, every
        reconciled Job, and every watch event (see run()), and likewise for pods (see
        run_pods()). Both watches must be progressing: a stalled pod watch leaves every
        job 'queued' for its whole run.
        """
        oldest = min(self.last_progress, self.last_pod_progress)
        return bool(self.is_alive()) and time.monotonic() - oldest < WATCHER_STALL_SECONDS

    def close(self):
        if self.stream:
            self.stream.close()
            self.stream = None
        if self.thread and self.thread.is_alive():
            self.thread.join(timeout=3)
            self.thread = None
        if self.pod_thread and self.pod_thread.is_alive():
            self.pod_thread.join(timeout=3)
            self.pod_thread = None


def get_namespace():
    # When running in a pod, the namespace should be determined automatically,
    # otherwise we assume the local development is in the default namespace
    try:
        with open('/var/run/secrets/kubernetes.io/serviceaccount/namespace', 'r') as file:
            namespace = file.read().replace('\n', '')
    except:
        namespace = app_config['kubernetes_jobs']['defaults']['namespace']

    return namespace


def generate_uuid():
    return str(uuid.uuid4()).replace("-", "")


def get_job_name_from_id(job_type, job_id):
    return 'mmli-job-{}-{}'.format(job_type, job_id)


def get_job_root_dir_from_id(job_type, job_id):
    return os.path.join(app_config['kubernetes_jobs']['defaults']['workingVolume']['mountPath'], 'jobs', job_type, job_id)


def list_job_output_files(job_type, job_id):
    job_filepaths = []
    try:
        job_output_dir = os.path.join(get_job_root_dir_from_id(job_type, job_id), 'out')
        log.debug(f'Listing job files ({job_type}-{job_id}) [{job_output_dir}]:')
        if os.path.isdir(job_output_dir):
            for dirpath, dirnames, filenames in os.walk(job_output_dir):
                for filename in filenames:
                    filepath = os.path.join(dirpath, filename)
                    if not filename.startswith('.') and os.path.isfile(filepath):
                        job_filepaths.append(filepath)
                        log.debug(filepath)
    except Exception as e:
        log.error(str(e))
        raise e
    return job_filepaths


def list_jobs(job_type=None, job_id=None):
    jobs = []
    response = {
        'jobs': jobs,
        'status': STATUS_OK,
        'message': '',
    }
    try:
        namespace = get_namespace()
        if job_id:
            api_response = api_batch_v1.list_namespaced_job(
                namespace=namespace,
                label_selector=f'jobId={job_id}',
            )
        else:
            api_response = api_batch_v1.list_namespaced_job(
                namespace=namespace,
                label_selector=f'type=mmli-job',
            )
        ## ref: https://github.com/kubernetes-client/python/blob/549482d8842a47c8b51122422e879e7cc497bf88/kubernetes/docs/V1Job.md
        for item in api_response.items:
            envvars = []
            for envvar in item.spec.template.spec.containers[0].env:
                envvars.append({
                    'name': envvar.name,
                    'value': envvar.value,
                })
            command = []
            for command_element in item.spec.template.spec.containers[0].command:
                command.append(command_element.strip())

            run_id = item.metadata.labels['runId']
            job_id = item.metadata.labels['jobId']
            job_type = item.metadata.labels['jobType']
            owner_id = item.metadata.labels['ownerId']

            job = {
                'name': item.metadata.name,
                ## CreationTimestamp is a timestamp representing the server time when this object was created.
                'creation_time': item.metadata.creation_timestamp,
                'job_id': job_id,
                'job_type': job_type,
                'run_id': run_id,
                'owner_id': owner_id,
                'command': command,
                'environment': envvars,
                'output_files': list_job_output_files(job_type, job_id),
                'status': {
                    ## active: The number of actively running pods.
                    'active': True if item.status.active else False,
                    ## start_time: Represents time when the job was acknowledged by the job controller.
                    'start_time': item.status.start_time,
                    ## completion_time: Represents time when the job was completed.
                    'completion_time': item.status.completion_time,
                    ## succeeded: The number of pods which reached phase Succeeded.
                    'succeeded': True if item.status.succeeded else False,
                    ## failed: The number of pods which reached phase Failed.
                    'failed': True if item.status.failed else False,
                },
            }
            jobs.append(job)
        response['jobs'] = jobs
    except Exception as e:
        msg = str(e)
        log.error(msg)
        response['status'] = STATUS_ERROR
        response['message'] = msg
    return response


def get_image_digest(job_type: str, job_id: str) -> Optional[str]:
    """Return the immutable image digest the job's pod is running, if it can be read.

    The configured image reference is not enough to reproduce a result: several tools
    are configured without any tag at all, which resolves to :latest, and a tag can be
    repointed at new content at any time. The digest is the only identifier that names
    exactly what executed.

    It has to come from the pod rather than the Job: a V1Job carries the pod *template*
    (the same mutable reference already stored on the row), while the resolved digest
    appears on the pod's containerStatuses once the image is pulled. That means it can
    only be captured while the pod exists -- after ttlSecondsAfterFinished elapses there
    is nothing left to ask.

    Returns None rather than raising. Provenance is worth recording but never worth
    failing a job over, and this runs inside the watch loop.
    """
    try:
        pods = api_v1.list_namespaced_pod(
            namespace=get_namespace(),
            label_selector=f'job-name={get_job_name_from_id(job_type, job_id)}',
            _request_timeout=KUBE_REQUEST_TIMEOUT,
        )
        for pod in pods.items:
            # Only `job` runs the tool. `post-job` is the pod's one regular container, so
            # reading container_statuses alone records the backend's digest instead.
            container_status = _job_container_status(pod)
            if container_status is not None:
                image_id = container_status.image_id
                if not image_id:
                    continue
                # Runtimes report this inconsistently: containerd gives a bare
                # "repo@sha256:...", older Docker gives "docker-pullable://repo@sha256:...".
                # Keep the repo@digest portion, which is what identifies the content.
                if '://' in image_id:
                    image_id = image_id.split('://', 1)[1]
                if '@' in image_id:
                    return image_id
    except Exception as ex:
        log.debug(f'Could not read image digest for job[{job_type}] {job_id}: {ex}')
    return None


def delete_job(job_type: str, job_id: str) -> None:
    # job_type is required: Kubernetes Job names are built from both parts, so calling
    # this with only an id raised TypeError on every invocation. Nothing called it.
    namespace = get_namespace()
    job_name = get_job_name_from_id(job_type, job_id)
    # config_map_name = f'''{job_name}-positions'''
    body = client.V1DeleteOptions(propagation_policy='Background')
    api_response = None
    try:
        api_response = api_batch_v1.delete_namespaced_job(
            namespace=namespace,
            name=job_name,
            body=body,
        )
    except ApiException as e:
        ## No need to raise exception for 404 not found errors
        log.error(f'''Error deleting Kubernetes Job: {e}''')
        if api_response:
            log.error(json.dumps(api_response))
    except Exception as e:
        log.error(f'''Error deleting Kubernetes Job: {e}''')
        raise

    # XXX: Jobs don't currently use a configmap, but they could...
    # try:
    #     api_response = api_v1.delete_namespaced_config_map(
    #         namespace=namespace,
    #         name=config_map_name,
    #         body=body,
    #     )
    # except ApiException as e:
    #     ## No need to raise exception for 404 not found errors
    #     log.error(f'''Error deleting Kubernetes ConfigMap: {e}''')
    #     if api_response:
    #         log.error(json.dumps(api_response))
    # except Exception as e:
    #     log.error(f'''Error deleting Kubernetes ConfigMap: {e}''')
    #     raise


def create_job(job_type, job_id, run_id=None, image_name=None, command=None, owner_id=None, replicas=1, environment=None):
    if environment is None:
        environment = []
    log.info(f'Creating KubeJob with ID={job_id}')

    if job_type not in app_config['kubernetes_jobs']:
        log.error(f'Cannot find config for job_type={job_type}')
        return {
            'job_id': None,
            'message': None,
            'command': None,
            'image': None,
            'status': STATUS_ERROR,
        }

    try:
        pullSecrets = app_config['kubernetes_jobs'][job_type]['imagePullSecrets']
        log.debug(f"Using image pullSecrets={pullSecrets}")
    except:
        pullSecrets = None
        log.debug(f"Using default: pullSecrets=None")

    # Set the image pull policy if specified; otherwise set semi-intelligently
    try:
        pullPolicy = app_config['kubernetes_jobs'][job_type]['imagePullPolicy']
    except:
        pullPolicy = 'Always'
        log.debug(f"Using default: pullPolicy=Always")

    response = {
        'job_id': None,
        'message': None,
        'image': image_name,
        'command': command,
        'status': STATUS_OK,
    }

    try:
        namespace = get_namespace()
        if job_id is None:
            job_id = generate_uuid()
        if not run_id:
            run_id = job_id
        job_name = get_job_name_from_id(job_type, job_id)
        # config_map_name = f'''{job_name}-positions'''
        job_root_dir = get_job_root_dir_from_id(job_type, job_id)
        job_output_dir = os.path.join(job_root_dir, 'out')
        job_input_dir = os.path.join(job_root_dir, 'in')

        # Set environment-specific configuration for Job definition
        templateFile = "job.tpl.yaml"
        project_subpath = ''

        # all_volumes = [{
        #     'name': 'positions-volume',
        #     'configMapName': config_map_name,
        #     'mountPath': '/etc/cutout/positions.csv',
        #     'subPath': 'positions.csv',
        #     'readOnly': True,
        # }]

        default_job_vols = app_config['kubernetes_jobs']['defaults']['volumes']
        individual_job_vols = app_config['kubernetes_jobs'][job_type]['volumes'] if 'volumes' in app_config['kubernetes_jobs'][job_type] else []

        all_volumes = []
        for volume in default_job_vols:
            all_volumes.append(volume)
        if job_type != JobType.DEFAULT:
            for volume in individual_job_vols:
                all_volumes.append(volume)

        # Include secrets, if necessary (e.g. ReactionMiner for HuggingFace API token)
        secrets = []
        if 'secrets' in app_config['kubernetes_jobs'][job_type]:
            secrets = app_config['kubernetes_jobs'][job_type]['secrets']

        jobCompleteApiUrl = f'''{app_config['server']['protocol']}://{os.path.join(
            app_config['server']['hostName'],
            app_config['server']['basePath'],
            app_config['server']['apiBasePath'],
            'uws/report'
        )}'''

        with open(os.path.join(os.path.dirname(__file__), 'templates', templateFile)) as f:
            templateText = f.read()
        jinja_template = env.from_string(templateText)

        log.debug(f'Creating jinja with jinja_template={templateText}')

        yaml_template = jinja_template.render(
            name=job_name,
            runId=run_id,
            jobId=job_id,
            jobType=job_type,
            ownerId=owner_id,
            namespace=namespace,
            backoffLimit=0,
            replicas=replicas,
            ## CAUTION: Discrepancy between the UID of the image user and the UWS API server UID
            ##          will create permissions problems. For example, if the job UID is 1001 and
            ##          the server UID is 1000, then files created by the job will not in general
            ##          allow the server to delete them when cleaning up deleted jobs.
            image={
                'repository': image_name,
                'pull_policy': pullPolicy,
                'pull_secrets': pullSecrets
            },
            command=command,
            runtimeClassName=app_config['kubernetes_jobs'][job_type]['runtimeClassName'] if 'runtimeClassName' in app_config['kubernetes_jobs'][job_type] else None,
            nodeSelector=app_config['kubernetes_jobs'][job_type]['nodeSelector'] if 'nodeSelector' in app_config['kubernetes_jobs'][job_type] else None,
            tolerations=app_config['kubernetes_jobs'][job_type]['tolerations'] if 'tolerations' in app_config['kubernetes_jobs'][job_type] else None,
            prejob_command=app_config['kubernetes_jobs'][job_type]['prejob_command'] if 'prejob_command' in app_config['kubernetes_jobs'][job_type] else None,
            minio_server=MINIO_SERVER,
            environment=environment,
            uws_root_dir=app_config['kubernetes_jobs']['defaults']['workingVolume']['mountPath'],
            job_output_dir=job_output_dir,
            job_input_dir=job_input_dir,
            project_subpath=project_subpath,
            initContainers=app_config['kubernetes_jobs'][job_type]['initContainers'] if 'initContainers' in app_config['kubernetes_jobs'][job_type] else [],
            securityContext=app_config['kubernetes_jobs'][job_type]['securityContext'] if 'securityContext' in app_config['kubernetes_jobs'][job_type] else None,
            shmSizeLimit=app_config['kubernetes_jobs'][job_type]['shmSizeLimit'] if 'shmSizeLimit' in app_config['kubernetes_jobs'][job_type] else None,
            workingVolume=app_config['kubernetes_jobs']['defaults']['workingVolume'],
            volumes=all_volumes,
            secrets=secrets,
            resources=app_config['kubernetes_jobs'][job_type]['resources'] if 'resources' in app_config['kubernetes_jobs'][job_type] else app_config['kubernetes_jobs']['defaults']['resources'],
            # apiToken=config['jwt']['hs256Secret'],
            apiToken='dummy',
            jobCompleteApiUrl=jobCompleteApiUrl,
            releaseName=RELEASE_NAME,
            ttlSecondsAfterFinished=app_config['kubernetes_jobs']['defaults']['ttlSecondsAfterFinished'],
            activeDeadlineSeconds=app_config['kubernetes_jobs']['defaults']['activeDeadlineSeconds'],
        )
        log.debug(f'After jinja with jinja_template...')
        job_body = yaml.safe_load(yaml_template)
        if DEBUG:
            log.debug("Job {}:\n{}".format(job_name, yaml.dump(job_body, indent=2)))
        log.debug(f'After safe_load')
        api_response = api_batch_v1.create_namespaced_job(
            namespace=namespace, body=job_body
        )
        log.debug(f'After api_batch_v1.')
        response['job_id'] = job_id

        log.info(f"Job {job_name} created: {job_id}")
    # TODO: Is there additional information to obtain from the ApiException?
    # except ApiException as e:
    #     msg = str(e)
    #     log.error(msg)
    #     response['status'] = global_vars.STATUS_ERROR
    #     response['message'] = msg
    except ApiException as e:
        msg = str(e)
        log.error(f'Failed creating Kubernetes job: {msg}')
        response['message'] = msg
        response['status'] = STATUS_ERROR
    return response
