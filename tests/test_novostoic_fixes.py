import json
from unittest.mock import AsyncMock

import pytest
from fastapi import HTTPException
from jsonschema import Draft202012Validator

from models.enums import JobType
from services import job_builder, tool_registry
from services.novostoic_service import NovostoicService


def _validate_dgpredictor(payload):
    schema = tool_registry.get_input_schema("novostoic-dgpredictor")
    return list(Draft202012Validator(schema).iter_errors(payload))


class TestDgPredictorSchemaAndNormalization:
    def test_schema_accepts_canonical_add_info_and_legacy_shapes(self):
        canonical = {
            "ph": 6,
            "ionic_strength": 0.05,
            "reactions": [
                {
                    "type": "keggId",
                    "reaction_keggid": "C01745 + C00004 <=> N00001 + C00003 + C00001",
                    "add_info": {"N00001": "InChI=1S/C14H12O"},
                }
            ],
        }
        no_novel = {
            "ph": 7,
            "ionic_strength": 0.3,
            "reactions": [
                {
                    "type": "keggId",
                    "reaction_keggid": "C00001 + C00002 <=> C00003 + C00004",
                }
            ],
        }
        legacy = {
            "ph": 7,
            "ionic_strength": 0.3,
            "reactions": [
                {
                    "type": "keggId",
                    "reaction_keggid": "C01745 + C00004 <=> N00001 + C00003 + C00001",
                    "molecule_number": "N00001",
                    "molecule_inchi_or_smiles": "InChI=1S/C14H12O",
                }
            ],
        }

        assert _validate_dgpredictor(canonical) == []
        assert _validate_dgpredictor(no_novel) == []
        assert _validate_dgpredictor(legacy) == []

    def test_schema_rejects_half_legacy_keggid_reaction(self):
        half_legacy = {
            "ph": 7,
            "ionic_strength": 0.3,
            "reactions": [
                {
                    "type": "keggId",
                    "reaction_keggid": "C01745 + C00004 <=> N00001 + C00003 + C00001",
                    "molecule_number": "N00001",
                }
            ],
        }
        assert _validate_dgpredictor(half_legacy) != []

    def test_prepare_job_coerces_strings_and_normalizes_legacy_keggid(self, fake_minio):
        raw = json.dumps({
            "ph": "6",
            "ionic_strength": "0.05",
            "reactions": [
                {
                    "type": "keggId",
                    "reaction_keggid": "C01745 + C00004 <=> N00001 + C00003 + C00001",
                    "molecule_number": "N00001",
                    "molecule_inchi_or_smiles": "InChI=1S/C14H12O",
                },
                {
                    "type": "keggId",
                    "reaction_keggid": "C00001 + C00002 <=> C00003 + C00004",
                },
            ],
        })

        prepared = job_builder.prepare_job(JobType.NOVOSTOIC_DGPREDICTOR, "job-dg-1", raw, fake_minio)
        uploaded = json.loads(fake_minio.get_file(JobType.NOVOSTOIC_DGPREDICTOR, "job-dg-1/in/input.json"))

        assert uploaded == json.loads(prepared.job_info)
        assert uploaded["ph"] == 6.0 and isinstance(uploaded["ph"], float)
        assert uploaded["ionic_strength"] == 0.05 and isinstance(uploaded["ionic_strength"], float)
        assert uploaded["reactions"][0]["add_info"] == {"N00001": "InChI=1S/C14H12O"}
        assert uploaded["reactions"][1]["add_info"] == {}

    def test_prepare_job_preserves_zero_and_rejects_invalid_numbers(self, fake_minio):
        zero_raw = json.dumps({"ph": "0", "ionic_strength": 0, "reactions": []})
        job_builder.prepare_job(JobType.NOVOSTOIC_DGPREDICTOR, "job-dg-zero", zero_raw, fake_minio)
        uploaded = json.loads(fake_minio.get_file(JobType.NOVOSTOIC_DGPREDICTOR, "job-dg-zero/in/input.json"))
        assert uploaded["ph"] == 0.0
        assert uploaded["ionic_strength"] == 0.0

        for bad in [{"ph": "abc", "ionic_strength": 0.3}, {"ph": True, "ionic_strength": 0.3}, {"ph": "nan", "ionic_strength": 0.3}]:
            with pytest.raises(HTTPException) as exc_info:
                job_builder.prepare_job(JobType.NOVOSTOIC_DGPREDICTOR, "job-dg-bad", json.dumps(bad), fake_minio)
            assert exc_info.value.status_code == 400


class TestNovostoicPostProcessing:
    @pytest.mark.asyncio
    async def test_enzrank_handles_null_add_info(self, fake_minio, monkeypatch):
        fake_minio.put(
            JobType.NOVOSTOIC_ENZRANK,
            "job-er-1/out/output.json",
            json.dumps({
                "primaryPrecursor": "C00149",
                "addInfo": None,
                "results": [{"enzymeSequence": "A0A4P8WFA8:MTK", "activityScore": 0.9}],
            }).encode("utf-8"),
        )
        validate_mock = AsyncMock(return_value={"kegg_id": "C00149", "name": "(S)-malate"})
        monkeypatch.setattr("services.novostoic_service.validate_chemical", validate_mock)

        out = await NovostoicService.enzRankResultPostProcess(JobType.NOVOSTOIC_ENZRANK, "job-er-1", fake_minio, db=None)
        validate_mock.assert_awaited_once_with("C00149", None)
        assert out["primaryPrecursor"] == {"kegg_id": "C00149", "name": "(S)-malate"}
        assert out["results"][0]["activityScore"] == 0.9

    @pytest.mark.asyncio
    async def test_enzrank_still_parses_prefixed_add_info(self, fake_minio, monkeypatch):
        fake_minio.put(
            JobType.NOVOSTOIC_ENZRANK,
            "job-er-2/out/output.json",
            json.dumps({
                "primaryPrecursor": "N00001",
                "addInfo": "N00001:O=C(O)C[C@H](O)C(=O)O",
                "results": [],
            }).encode("utf-8"),
        )
        validate_mock = AsyncMock(return_value={"smiles": "O=C(O)C[C@H](O)C(=O)O"})
        monkeypatch.setattr("services.novostoic_service.validate_chemical", validate_mock)

        out = await NovostoicService.enzRankResultPostProcess(JobType.NOVOSTOIC_ENZRANK, "job-er-2", fake_minio, db=None)
        validate_mock.assert_awaited_once_with("O=C(O)C[C@H](O)C(=O)O", None)
        assert out["primaryPrecursor"] == {"smiles": "O=C(O)C[C@H](O)C(=O)O"}

    @pytest.mark.asyncio
    async def test_dgpredictor_missing_output_returns_none(self, fake_minio):
        out = await NovostoicService.dgPredictorResultPostProcess(JobType.NOVOSTOIC_DGPREDICTOR, "missing", fake_minio, db=None)
        assert out is None
