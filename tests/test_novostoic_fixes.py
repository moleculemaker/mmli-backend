import json
from unittest.mock import AsyncMock

import pytest
from fastapi import HTTPException
from jsonschema import Draft202012Validator
from pydantic import ValidationError

from models.enums import JobType
from models.novostoicRequestBodies import DgPredictorRequestBody
from routers.v1.jobs import _parse_json_strict
from services import job_builder, tool_registry
from services.novostoic_service import NovostoicService


def _validate_dgpredictor(payload):
    schema = tool_registry.get_input_schema("novostoic-dgpredictor")
    return list(Draft202012Validator(schema).iter_errors(payload))


def _valid_kegg_reaction(**overrides):
    base = {
        "type": "keggId",
        "reaction_keggid": "C01745 + C00004 <=> N00001 + C00003 + C00001",
    }
    base.update(overrides)
    return base


class TestDgPredictorSchemaAndNormalization:
    def test_schema_accepts_canonical_add_info_and_legacy_shapes(self):
        canonical = {
            "ph": 6,
            "ionic_strength": 0.05,
            "reactions": [_valid_kegg_reaction(add_info={"N00001": "InChI=1S/C14H12O"})],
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
                _valid_kegg_reaction(
                    molecule_number="N00001",
                    molecule_inchi_or_smiles="InChI=1S/C14H12O",
                )
            ],
        }
        smiles_rxn = {
            "ph": 7,
            "ionic_strength": 0.1,
            "reactions": [{"type": "smiles", "smiles": "CC(=O)O>>CC(=O)N"}],
        }

        assert _validate_dgpredictor(canonical) == []
        assert _validate_dgpredictor(no_novel) == []
        assert _validate_dgpredictor(legacy) == []
        assert _validate_dgpredictor(smiles_rxn) == []

    @pytest.mark.parametrize(
        "bad_payload",
        [
            {"ph": 7, "ionic_strength": 0.3, "reactions": []},
            {
                "ph": 7,
                "ionic_strength": 0.3,
                "reactions": [_valid_kegg_reaction(molecule_number="N00001")],
            },
            {
                "ph": 7,
                "ionic_strength": 0.3,
                "reactions": [_valid_kegg_reaction(molecule_inchi_or_smiles="O")],
            },
            {
                "ph": 7,
                "ionic_strength": 0.3,
                "reactions": [
                    _valid_kegg_reaction(
                        add_info={"N00001": "O"},
                        molecule_number="N00001",
                        molecule_inchi_or_smiles="O",
                    )
                ],
            },
            {
                "ph": 7,
                "ionic_strength": 0.3,
                "reactions": [_valid_kegg_reaction(add_info={"": "O"})],
            },
            {
                "ph": 7,
                "ionic_strength": 0.3,
                "reactions": [{"type": "smiles", "smiles": ""}],
            },
            {
                "ph": 7,
                "ionic_strength": 0.3,
                "reactions": [{"type": "unknown", "smiles": "C>>C"}],
            },
        ],
    )
    def test_schema_rejects_invalid_dgpredictor_payloads(self, bad_payload):
        assert _validate_dgpredictor(bad_payload) != []

    def test_pydantic_model_rejects_empty_and_mixed_novel_fields(self):
        with pytest.raises(ValidationError):
            DgPredictorRequestBody(
                jobId="j1",
                user_email="u@example.com",
                ph=7.0,
                ionic_strength=0.1,
                reactions=[],
            )
        with pytest.raises(ValidationError):
            DgPredictorRequestBody(
                jobId="j1",
                user_email="u@example.com",
                ph=7.0,
                ionic_strength=0.1,
                reactions=[
                    _valid_kegg_reaction(
                        add_info={"N00001": "O"},
                        molecule_number="N00001",
                        molecule_inchi_or_smiles="O",
                    )
                ],
            )

    def test_prepare_job_coerces_strings_and_normalizes_legacy_keggid(self, fake_minio):
        raw = json.dumps({
            "ph": "6",
            "ionic_strength": "0.05",
            "reactions": [
                _valid_kegg_reaction(
                    molecule_number="N00001",
                    molecule_inchi_or_smiles="InChI=1S/C14H12O",
                ),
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

        # The stored job_info is what GET /v1/jobs/{id} returns, so it must be accepted back.
        assert _validate_dgpredictor(uploaded) == []
        resubmitted = job_builder.prepare_job(
            JobType.NOVOSTOIC_DGPREDICTOR, "job-dg-2", prepared.job_info, fake_minio)
        assert json.loads(resubmitted.job_info) == uploaded

    def test_prepare_job_preserves_zero_and_rejects_invalid_inputs(self, fake_minio):
        zero_raw = json.dumps({
            "ph": "0",
            "ionic_strength": 0,
            "reactions": [{"type": "smiles", "smiles": "CC(=O)O>>CC(=O)N"}],
        })
        job_builder.prepare_job(JobType.NOVOSTOIC_DGPREDICTOR, "job-dg-zero", zero_raw, fake_minio)
        uploaded = json.loads(fake_minio.get_file(JobType.NOVOSTOIC_DGPREDICTOR, "job-dg-zero/in/input.json"))
        assert uploaded["ph"] == 0.0
        assert uploaded["ionic_strength"] == 0.0

        bad_payloads = [
            {"ph": "abc", "ionic_strength": 0.3, "reactions": [{"type": "smiles", "smiles": "C>>C"}]},
            {"ph": True, "ionic_strength": 0.3, "reactions": [{"type": "smiles", "smiles": "C>>C"}]},
            {"ph": "1_0", "ionic_strength": 0.3, "reactions": [{"type": "smiles", "smiles": "C>>C"}]},
            {"ph": "   ", "ionic_strength": 0.3, "reactions": [{"type": "smiles", "smiles": "C>>C"}]},
            {"ph": "nan", "ionic_strength": 0.3, "reactions": [{"type": "smiles", "smiles": "C>>C"}]},
            {"ph": 7, "ionic_strength": 0.3, "reactions": []},
            {"ph": 7, "ionic_strength": 0.3, "reactions": [{"type": "bogus"}]},
            {
                "ph": 7,
                "ionic_strength": 0.3,
                "reactions": [_valid_kegg_reaction(molecule_number="N00001")],
            },
            {
                "ph": 7,
                "ionic_strength": 0.3,
                "reactions": [
                    _valid_kegg_reaction(
                        add_info={"N00001": "O"},
                        molecule_number="N00001",
                        molecule_inchi_or_smiles="O",
                    )
                ],
            },
        ]
        for bad in bad_payloads:
            with pytest.raises(HTTPException) as exc_info:
                job_builder.prepare_job(JobType.NOVOSTOIC_DGPREDICTOR, "job-dg-bad", json.dumps(bad), fake_minio)
            assert exc_info.value.status_code == 400

    def test_v1_strict_json_parser_rejects_nan_and_infinity(self):
        for bad_json in ['{"ph": NaN}', '{"ph": Infinity}', '{"ph": -Infinity}',
                         '{"ph": 1e999}', '{"ph": -1e999}']:
            with pytest.raises(ValueError):
                _parse_json_strict(bad_json)
        assert _parse_json_strict('{"ph": 7.5, "n": 3}') == {"ph": 7.5, "n": 3}


class TestNovostoicPostProcessing:
    @pytest.mark.asyncio
    async def test_enzrank_handles_null_and_malformed_add_info(self, fake_minio, monkeypatch):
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
    async def test_enzrank_falls_back_cleanly_when_empty_suffix_and_unvalidated(self, fake_minio, monkeypatch):
        fake_minio.put(
            JobType.NOVOSTOIC_ENZRANK,
            "job-er-empty-rhs/out/output.json",
            json.dumps({
                "primaryPrecursor": "O=C(O)C",
                "addInfo": "N00001:",
                "results": [],
            }).encode("utf-8"),
        )
        validate_mock = AsyncMock(return_value=None)
        monkeypatch.setattr("services.novostoic_service.validate_chemical", validate_mock)
        monkeypatch.setattr("services.novostoic_service.draw_chemical_svg", lambda _: "<svg/>")

        out = await NovostoicService.enzRankResultPostProcess(
            JobType.NOVOSTOIC_ENZRANK, "job-er-empty-rhs", fake_minio, db=None
        )
        validate_mock.assert_awaited_once_with("O=C(O)C", None)
        assert out["primaryPrecursor"] == {
            "name": "O=C(O)C",
            "is_cofactor": False,
            "type": "smiles",
            "value": "O=C(O)C",
            "structure": "<svg/>",
        }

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
    async def test_dgpredictor_handles_missing_output_and_unvalidated_molecules(self, fake_minio, monkeypatch):
        assert await NovostoicService.dgPredictorResultPostProcess(
            JobType.NOVOSTOIC_DGPREDICTOR, "missing", fake_minio, db=None
        ) is None

        fake_minio.put(
            JobType.NOVOSTOIC_DGPREDICTOR,
            "job-dg-out/out/output.json",
            json.dumps([
                {
                    "reaction": "CCO>>CC=O",
                    "molecules": {"CCO": -1, "N00001": 1},
                    "novelMolecules": {"N00001": "InChI=1S/bad"},
                    "gibbsEnergy": -12.3,
                    "std": 0.4,
                }
            ]).encode("utf-8"),
        )
        validate_mock = AsyncMock(return_value=None)
        monkeypatch.setattr("services.novostoic_service.validate_chemical", validate_mock)

        def fail_svg(_value):
            raise ValueError("invalid molecule")

        monkeypatch.setattr("services.novostoic_service.draw_chemical_svg", fail_svg)

        out = await NovostoicService.dgPredictorResultPostProcess(
            JobType.NOVOSTOIC_DGPREDICTOR, "job-dg-out", fake_minio, db=None
        )
        assert out[0]["molecules"]["CCO"] == {
            "amount": -1,
            "name": "CCO",
            "is_cofactor": False,
            "type": "smiles",
            "value": "CCO",
            "structure": None,
        }
        assert out[0]["molecules"]["N00001"] == {
            "amount": 1,
            "is_cofactor": False,
            "type": "inchi",
            "value": "InChI=1S/bad",
            "structure": None,
        }
