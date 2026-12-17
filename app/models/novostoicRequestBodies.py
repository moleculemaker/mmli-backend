from typing import Dict, List, Literal, Optional, Union
from pydantic import BaseModel, Field, model_validator

class OptstoicRequestBody(BaseModel):
    jobId: str
    user_email: str
    primary_precursor: str
    target_molecule: str


class NovostoicRequestBody(BaseModel):
    jobId: str
    user_email: str
    
    stoic: str
    substrate: str
    product: str
    max_steps: int
    iterations: int

    # BG: comment out as those are not used
    # is_thermodynamic_feasible: bool
    # thermodynamical_feasible_reaction_only: bool
    # use_enzyme_selection: bool
    # num_enzyme_candidates: int


class DgPredictorRequestBody(BaseModel):
    class ReactionSmiles(BaseModel):
        type: Literal["smiles"]
        smiles: str = Field(min_length=1)

    class ReactionKeggId(BaseModel):
        type: Literal["keggId"]
        reaction_keggid: str = Field(min_length=1)
        add_info: Optional[Dict[str, str]] = None
        molecule_number: Optional[str] = Field(default=None, min_length=1)
        molecule_inchi_or_smiles: Optional[str] = Field(default=None, min_length=1)

        @model_validator(mode="after")
        def validate_novel_molecule_fields(self):
            has_num = self.molecule_number is not None
            has_struct = self.molecule_inchi_or_smiles is not None
            if has_num != has_struct:
                raise ValueError(
                    "molecule_number and molecule_inchi_or_smiles must be provided together"
                )
            if self.add_info is not None and has_num:
                raise ValueError(
                    "add_info cannot be combined with legacy molecule_number/molecule_inchi_or_smiles"
                )
            return self
    
    jobId: str
    user_email: str

    ph: float
    ionic_strength: float
    reactions: List[Union[ReactionSmiles, ReactionKeggId]] = Field(min_length=1)


class EnzRankRequestBody(BaseModel):
    jobId: str
    user_email: str

    primary_precursor: str
    enzyme_sequence: str