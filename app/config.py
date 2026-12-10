import os
import logging
import yaml

from collections import ChainMap
from dotenv import load_dotenv

from models.enums import JobTypes


def get_logger(name):
    logger = logging.getLogger(name)
    try:
        logger.setLevel(SERVER_LOGLEVEL.upper())
    except:
        logger.setLevel('INFO')
    return logger


# Load env from .env file, if present
load_dotenv()

# Configuration files for all application settings
CONFIG_FILEPATH = os.getenv('CONFIG_FILEPATH', 'cfg/config.yaml')
SECRET_FILEPATH = os.getenv('SECRET_FILEPATH', 'cfg/secret.yaml')

# Configure logging
logging.basicConfig(format='%(asctime)s [%(name)-12s] %(levelname)-8s %(message)s')
log = get_logger(__name__)

# Load configuration + secrets files
with open(CONFIG_FILEPATH, "r") as server_yaml_file:
    # app_config takes on the format in cfg/config.yaml
    app_config = yaml.load(server_yaml_file, Loader=yaml.FullLoader)

    # Logged before the secrets below are merged in, so they never reach the log.
    log.info(f'Server configuration: {str(app_config)}', )

    try:
        with open(SECRET_FILEPATH, "r") as secret_yaml_file:
            # app_secrets takes on the format in cfg/secrets.yaml
            secrets_file = yaml.load(secret_yaml_file, Loader=yaml.FullLoader)

            # app_config is a merged dictionary contains both config_file and secrets_file
            app_config['minio']['accessKey'] = secrets_file['minio_accessKey']
            app_config['minio']['secretKey'] = secrets_file['minio_secretKey']
            app_config['auth']['hcaptcha_secret'] = secrets_file['auth_hcaptcha_secret']

            app_config['db'] = {}
            app_config['db']['url'] = secrets_file['database_url']
    except Exception as ex:
        # Log only the exception type: a YAML parse error quotes the offending line of the
        # secrets file, and a KeyError names what is missing, so the message can carry secrets.
        log.error(f'Failed to load secrets file {SECRET_FILEPATH}: {type(ex).__name__}')

log.info(f'Valid job types : {str(JobTypes)}')

# Override app_config with some individual environment variables
# TODO: Is this needed??

SERVER_LOGLEVEL = os.getenv('LOGLEVEL', app_config['server']['loglevel'])
DEBUG = SERVER_LOGLEVEL.lower() == 'debug'
log.setLevel(SERVER_LOGLEVEL)

SQLALCHEMY_DATABASE_URL = os.getenv("SQLALCHEMY_DATABASE_URL", app_config['db']['url'] if 'db' in app_config and 'url' in app_config['db'] else '')
MINIO_SERVER = os.getenv("MINIO_SERVER", app_config['minio']['server'])
MINIO_ACCESS_KEY = os.getenv("MINIO_ACCESS_KEY", app_config['minio']['accessKey'] if 'minio' in app_config and 'accessKey' in app_config['minio'] else '')
MINIO_SECRET_KEY = os.getenv("MINIO_SECRET_KEY", app_config['minio']['secretKey'] if 'minio' in app_config and 'secretKey' in app_config['minio'] else '')
RELEASE_NAME = os.getenv('RELEASE_NAME', 'dummy')

CHEMSCRAPER_API_BASE_URL = os.getenv('CHEMSCRAPER_API_BASE_URL', app_config['external']['chemscraper']['apiBaseUrl'])

# OAUTH_USERINFO_URL = os.getenv('OAUTH_USERINFO_URL', app_config['auth']['userInfoUrl'])
# OAUTH_COOKIE_NAME = os.getenv('OAUTH_COOKIE_NAME', app_config['auth']['cookieName'])

# TODO: currently unused?
# HCAPTCHA_SECRET = os.getenv('HCAPTCHA_SECRET', app_config['auth']['hcaptcha_secret'])


# Group membership required to read the usage reports. Reports are aggregate-only, but
# they still describe who is using the service, so they are not public.
REPORTING_GROUP = os.getenv('REPORTING_GROUP', app_config.get('auth', {}).get('reportingGroup', ''))

# Secret used to derive the pseudonymous client fingerprint recorded on a submission.
# Absent by default and absent means disabled: fingerprints are stored as null rather
# than derived from a guessable or empty salt, because a fingerprint computed from a
# known salt is just a reversible encoding of the client IP.
ANALYTICS_SALT = os.getenv('ANALYTICS_SALT', '')

STATUS_OK = 'ok'
STATUS_ERROR = 'error'

# MMLI_SHARED_MOUNTPATH = os.getenv('MMLI_SHARED_MOUNTPATH', '/mnt/mmli/shared/')
