import pytest

from rxnutils.chem.template import ReactionTemplate
from rdkit import Chem


def _inverse_template(template: str) -> str:
    product, _, reactants = template.split(">")
    return f"{reactants}>>{product}"


def test_inherit_atom_map():
    reactants = "C[O:31][C:29]([CH2:28][c:27]1[cH:26][cH:25][cH:24][c:23]([OH:22])[cH:32]1)=[O:30].O[CH2:21][CH2:20][CH2:19][c:18]1[c:4]([O:3][CH2:2][CH3:1])[n:5][n:6](-[c:7]2[cH:8][cH:9][c:10]([C:11]([F:12])([F:13])[F:14])[cH:15][n:16]2)[cH:17]1"
    template = "([C:8]-[CH2;D2;+0:7]-[O;H0;D2;+0:5]-[c:6].[C:3]-[C:2](=[O;D1;H0:4])-[OH;D1;+0:1])>>(C-[O;H0;D2;+0:1]-[C:2](-[C:3])=[O;D1;H0:4].[OH;D1;+0:5]-[c:6]).(O-[CH2;D2;+0:7]-[C:8])"
    template = _inverse_template(template)

    template_obj = ReactionTemplate(template)
    outcomes = template_obj.apply(reactants)

    assert len(outcomes) == 2

    all_reactant_mappings = [
        atom.GetAtomMapNum()
        for atom in Chem.MolFromSmiles(reactants).GetAtoms()
        if atom.GetAtomMapNum() > 0
    ]

    # for outcome in outcomes:
    product_mappings = {
        atom.GetAtomMapNum()
        for atom in Chem.MolFromSmiles(outcomes[0][0]).GetAtoms()
        if atom.GetAtomMapNum() > 0
    }
    for mapping in all_reactant_mappings:
        assert mapping in product_mappings
