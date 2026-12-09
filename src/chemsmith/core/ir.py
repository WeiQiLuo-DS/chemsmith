"""Unified chemical intermediate representation (ChemIR) and semantic DisplayIntent."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Tuple
import re

from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors


ELECTRON_MASS = 0.00054858
PROTON_MASS = 1.00727647
NA_ION_MASS = 22.989218
MAX_ATOMIC_NUM_COMMON = 118

_ELEMENT_Z: Dict[str, int] = {}


def _element_z(symbol: str) -> int:
    if not _ELEMENT_Z:
        pt = Chem.GetPeriodicTable()
        for z in range(1, 119):
            _ELEMENT_Z[pt.GetElementSymbol(z)] = z
    sym = symbol.strip()
    if sym in _ELEMENT_Z:
        return _ELEMENT_Z[sym]
    return 0


@dataclass
class AtomIR:
    """Single atom or generic/superatom placeholder in ChemIR."""

    id: str
    element: str
    charge: int = 0
    radical: int = 0
    isotope: Optional[int] = None
    explicit_h: Optional[int] = None
    label: Optional[str] = None
    role: Optional[str] = None


@dataclass
class BondIR:
    """Chemical or coordinative bond in ChemIR."""

    id: str
    a: str
    b: str
    kind: str = "covalent"  # covalent | dative | partial | hbond | ionic
    order: float = 1.0
    double_position: Optional[str] = None  # Center | Left | Right


@dataclass
class StereoIR:
    """Stereochemical descriptor supporting 3D/CIP/axial/planar/coordination stereo."""

    kind: str  # tetrahedral | double_bond | axial | planar | coordination
    atoms: List[str]
    value: str  # R|S|E|Z|aR|aS|pR|pS|OC-6|SP-4|unspecified
    source: str = "explicit"
    params: Dict[str, Any] = field(default_factory=dict)  # e.g. {"parity": "CW"|"CCW", "nbr_order": [...]}


@dataclass
class GroupBoxIR:
    """Bracket, repeat unit, counterion, or TS enclosure."""

    kind: str
    atom_ids: List[str]
    charge: Optional[int] = None
    repeat_label: Optional[str] = None


@dataclass
class MotifTagIR:
    """Semantic motif hint identifying a scaffold subgraph without replacing atomic truth."""

    plugin: str
    atom_map: Dict[str, str]
    params: Dict[str, Any] = field(default_factory=dict)


@dataclass
class ChemIR:
    """Single source of truth for bidirectional read/write chemistry workflows."""

    atoms: List[AtomIR] = field(default_factory=list)
    bonds: List[BondIR] = field(default_factory=list)
    stereo: List[StereoIR] = field(default_factory=list)
    groups: List[GroupBoxIR] = field(default_factory=list)
    motifs: List[MotifTagIR] = field(default_factory=list)
    identity: Dict[str, Any] = field(default_factory=dict)
    issues: List[Dict[str, Any]] = field(default_factory=list)
    provenance: Dict[str, Any] = field(default_factory=dict)

    def atom_by_id(self, aid: str) -> AtomIR:
        for a in self.atoms:
            if a.id == aid:
                return a
        raise KeyError(f"Unknown AtomIR id: {aid}")

    def neighbor_ids(self, aid: str) -> List[str]:
        out: List[str] = []
        for b in self.bonds:
            if b.a == aid:
                out.append(b.b)
            elif b.b == aid:
                out.append(b.a)
        return out

    def has_non_closed_shell_features(self) -> bool:
        pt = Chem.GetPeriodicTable()
        non_metals = {
            "H", "B", "C", "N", "O", "F", "Si", "P", "S", "Cl", "As", "Se", "Br", "Te", "I",
        }
        for a in self.atoms:
            if a.element in ("R", "X", "*", "M") or a.label and a.element == "*":
                return True
            if a.radical > 0:
                return True
            if _element_z(a.element) > 0 and a.element not in non_metals:
                return True
        for b in self.bonds:
            if b.kind in ("dative", "partial", "hbond", "ionic"):
                return True
        for s in self.stereo:
            if s.kind in ("axial", "planar", "coordination"):
                return True
        for g in self.groups:
            if g.kind in ("repeat", "ts"):
                return True
        return False


@dataclass
class DisplayIntent:
    """Zero-coordinate Agent control surface over visual presentation."""

    style_pack: str = "standard_acs"
    abbreviate: Dict[str, Any] = field(
        default_factory=lambda: {"auto_fold": True, "expand": [], "force_abbreviate": {}}
    )
    balls: List[Dict[str, Any]] = field(default_factory=list)
    orientations: Dict[str, Any] = field(default_factory=dict)
    layout_policy: Optional[str] = None
    highlights: List[Dict[str, Any]] = field(default_factory=list)
    annotations: List[Dict[str, Any]] = field(default_factory=list)
    face_toward: List[Dict[str, Any]] = field(default_factory=list)
    scene: Dict[str, Any] = field(default_factory=lambda: {"kind": "single", "per_row": 4, "arrows": []})

    @classmethod
    def from_dict(cls, data: Optional[Dict[str, Any]]) -> "DisplayIntent":
        if not data:
            return cls()
        return cls(
            style_pack=str(data.get("style_pack", "standard_acs")),
            abbreviate=dict(data.get("abbreviate", {"auto_fold": True, "expand": [], "force_abbreviate": {}})),
            balls=list(data.get("balls", [])),
            orientations=dict(data.get("orientations", {})),
            layout_policy=data.get("layout_policy"),
            highlights=list(data.get("highlights", [])),
            annotations=list(data.get("annotations", [])),
            face_toward=list(data.get("face_toward", [])),
            scene=dict(data.get("scene", {"kind": "single", "per_row": 4, "arrows": []})),
        )


_BOND_ORDER_MAP = {
    1.0: Chem.BondType.SINGLE,
    1.5: Chem.BondType.AROMATIC,
    2.0: Chem.BondType.DOUBLE,
    3.0: Chem.BondType.TRIPLE,
}

_RDKIT_ORDER_MAP = {
    Chem.BondType.SINGLE: 1.0,
    Chem.BondType.AROMATIC: 1.5,
    Chem.BondType.DOUBLE: 2.0,
    Chem.BondType.TRIPLE: 3.0,
}


def ir_to_rdkit(ir: ChemIR) -> Tuple[Chem.Mol, Dict[str, int]]:
    """Convert ChemIR into a sanitized RDKit Mol with exact stereochemistry."""
    rw = Chem.RWMol()
    id_to_idx: Dict[str, int] = {}

    for a in ir.atoms:
        z = _element_z(a.element)
        atom = Chem.Atom(z)
        if a.charge:
            atom.SetFormalCharge(int(a.charge))
        if a.radical:
            atom.SetNumRadicalElectrons(int(a.radical))
        if a.isotope is not None:
            atom.SetIsotope(int(a.isotope))
        if a.explicit_h is not None:
            atom.SetNoImplicit(True)
            atom.SetNumExplicitHs(int(a.explicit_h))
        atom.SetProp("_ir_id", a.id)
        idx = rw.AddAtom(atom)
        id_to_idx[a.id] = idx

    for b in ir.bonds:
        bt = _BOND_ORDER_MAP.get(float(b.order), Chem.BondType.SINGLE)
        if b.kind == "dative":
            bt = Chem.BondType.DATIVE
        rw.AddBond(id_to_idx[b.a], id_to_idx[b.b], bt)

    # First apply parity-based chiral tags if stored explicitly
    deferred_cip: List[StereoIR] = []
    double_bond_specs: List[Tuple[int, int, int, int, str]] = []
    for st in ir.stereo:
        if st.kind == "tetrahedral" and st.atoms:
            cid = st.atoms[0]
            if cid not in id_to_idx:
                continue
            parity = st.params.get("parity")
            nbr_order = st.params.get("nbr_order")
            if parity in ("CW", "CCW"):
                # Match bond order on the atom in RWMol; if nbr_order matches current RDKit bond order,
                # direct tag applies; otherwise adjust by permutation parity!
                cidx = id_to_idx[cid]
                atom = rw.GetAtomWithIdx(cidx)
                actual_nbrs = [
                    b.GetOtherAtom(atom).GetIdx() for b in atom.GetBonds()
                ]
                tag = Chem.ChiralType.CHI_TETRAHEDRAL_CW if parity == "CW" else Chem.ChiralType.CHI_TETRAHEDRAL_CCW
                if nbr_order and len(nbr_order) == len(actual_nbrs):
                    mapped_order = [id_to_idx[nid] for nid in nbr_order if nid in id_to_idx]
                    if set(mapped_order) == set(actual_nbrs) and len(mapped_order) == len(actual_nbrs):
                        if _perm_parity(mapped_order, actual_nbrs) % 2 == 1:
                            tag = (
                                Chem.ChiralType.CHI_TETRAHEDRAL_CCW
                                if tag == Chem.ChiralType.CHI_TETRAHEDRAL_CW
                                else Chem.ChiralType.CHI_TETRAHEDRAL_CW
                            )
                atom.SetChiralTag(tag)
            elif st.value in ("R", "S"):
                deferred_cip.append(st)
        elif st.kind == "double_bond" and len(st.atoms) >= 4:
            # atoms: [a1, db1, db2, a2]
            a1, d1, d2, a2 = [id_to_idx[x] for x in st.atoms[:4]]
            bond = rw.GetBondBetweenAtoms(d1, d2)
            if bond is not None and st.value in ("E", "Z"):
                bond.SetStereoAtoms(a1, a2)
                b1 = rw.GetBondBetweenAtoms(a1, d1)
                b2 = rw.GetBondBetweenAtoms(d2, a2)
                if b1 is not None and b2 is not None:
                    b1.SetBondDir(
                        Chem.BondDir.ENDUPRIGHT if b1.GetBeginAtomIdx() == a1 else Chem.BondDir.ENDDOWNRIGHT
                    )
                    want_trans = st.value == "E"
                    b2.SetBondDir(
                        (Chem.BondDir.ENDUPRIGHT if b2.GetBeginAtomIdx() == d2 else Chem.BondDir.ENDDOWNRIGHT)
                        if want_trans
                        else (Chem.BondDir.ENDDOWNRIGHT if b2.GetBeginAtomIdx() == d2 else Chem.BondDir.ENDUPRIGHT)
                    )
                    double_bond_specs.append((a1, d1, d2, a2, st.value))

    mol = rw.GetMol()
    Chem.SanitizeMol(mol)

    # Resolve any purely-CIP-specified tetrahedral stereocenters deterministically
    if deferred_cip:
        for st in deferred_cip:
            cidx = id_to_idx[st.atoms[0]]
            atom = mol.GetAtomWithIdx(cidx)
            atom.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CW)
        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
        for _ in range(3):
            cip_map = dict(Chem.FindMolChiralCenters(mol, force=True, includeUnassigned=True, includeCIP=True))
            changed = False
            for st in deferred_cip:
                cidx = id_to_idx[st.atoms[0]]
                got = cip_map.get(cidx, "?")
                if got in ("R", "S") and got != st.value:
                    atom = mol.GetAtomWithIdx(cidx)
                    atom.InvertChirality()
                    changed = True
            if not changed:
                break
            Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    else:
        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)

    # Ensure each explicit E/Z double bond matches target CIP descriptor after AssignStereochemistry
    if double_bond_specs:
        flipped = False
        for a1, d1, d2, a2, target_ez in double_bond_specs:
            db = mol.GetBondBetweenAtoms(d1, d2)
            if db is None:
                continue
            want = Chem.BondStereo.STEREOE if target_ez == "E" else Chem.BondStereo.STEREOZ
            opp = Chem.BondStereo.STEREOZ if target_ez == "E" else Chem.BondStereo.STEREOE
            if db.GetStereo() == opp:
                b2 = mol.GetBondBetweenAtoms(d2, a2)
                if b2 is not None:
                    b2.SetBondDir(
                        Chem.BondDir.ENDDOWNRIGHT
                        if b2.GetBondDir() == Chem.BondDir.ENDUPRIGHT
                        else Chem.BondDir.ENDUPRIGHT
                    )
                    flipped = True
        if flipped:
            Chem.AssignStereochemistry(mol, cleanIt=True, force=True)

    return mol, id_to_idx


def _perm_parity(src: List[int], dst: List[int]) -> int:
    pos = {v: i for i, v in enumerate(dst)}
    arr = [pos[x] for x in src]
    inv = 0
    for i in range(len(arr)):
        for j in range(i + 1, len(arr)):
            if arr[i] > arr[j]:
                inv += 1
    return inv


def ir_from_rdkit(mol: Chem.Mol, prefix: str = "a") -> ChemIR:
    """Convert an RDKit Mol (with hydrogens already normalized as desired) into ChemIR."""
    m = Chem.Mol(mol)
    Chem.SanitizeMol(m)
    try:
        Chem.Kekulize(m, clearAromaticFlags=True)
    except Exception:
        pass
    Chem.AssignStereochemistry(m, cleanIt=True, force=True)

    atoms: List[AtomIR] = []
    idx_to_id: Dict[int, str] = {}
    for atom in m.GetAtoms():
        idx = atom.GetIdx()
        aid = f"{prefix}{idx + 1}"
        idx_to_id[idx] = aid
        exp_h = atom.GetNumExplicitHs() if atom.GetNoImplicit() else None
        atoms.append(
            AtomIR(
                id=aid,
                element=atom.GetSymbol(),
                charge=atom.GetFormalCharge(),
                radical=atom.GetNumRadicalElectrons(),
                isotope=atom.GetIsotope() or None,
                explicit_h=exp_h,
            )
        )

    bonds: List[BondIR] = []
    for bidx, bond in enumerate(m.GetBonds()):
        order = _RDKIT_ORDER_MAP.get(bond.GetBondType(), 1.0)
        kind = "dative" if bond.GetBondType() == Chem.BondType.DATIVE else "covalent"
        bonds.append(
            BondIR(
                id=f"{prefix}_b{bidx + 1}",
                a=idx_to_id[bond.GetBeginAtomIdx()],
                b=idx_to_id[bond.GetEndAtomIdx()],
                kind=kind,
                order=order,
            )
        )

    cip_map = dict(Chem.FindMolChiralCenters(m, force=True, includeUnassigned=True, includeCIP=True))
    stereo: List[StereoIR] = []
    for atom in m.GetAtoms():
        idx = atom.GetIdx()
        tag = atom.GetChiralTag()
        if idx in cip_map or tag in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
            nbr_ids = [idx_to_id[b.GetOtherAtom(atom).GetIdx()] for b in atom.GetBonds()]
            val = cip_map.get(idx, "unspecified")
            parity = None
            if tag == Chem.ChiralType.CHI_TETRAHEDRAL_CW:
                parity = "CW"
            elif tag == Chem.ChiralType.CHI_TETRAHEDRAL_CCW:
                parity = "CCW"
            stereo.append(
                StereoIR(
                    kind="tetrahedral",
                    atoms=[idx_to_id[idx], *nbr_ids],
                    value=val,
                    source="explicit" if val in ("R", "S") else "unspecified",
                    params={"parity": parity, "nbr_order": nbr_ids} if parity else {},
                )
            )

    for bond in m.GetBonds():
        bs = bond.GetStereo()
        if bs in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ):
            sat = list(bond.GetStereoAtoms())
            if len(sat) == 2:
                stereo.append(
                    StereoIR(
                        kind="double_bond",
                        atoms=[
                            idx_to_id[sat[0]],
                            idx_to_id[bond.GetBeginAtomIdx()],
                            idx_to_id[bond.GetEndAtomIdx()],
                            idx_to_id[sat[1]],
                        ],
                        value="E" if bs == Chem.BondStereo.STEREOE else "Z",
                        source="explicit",
                    )
                )

    ir = ChemIR(atoms=atoms, bonds=bonds, stereo=stereo)
    verify_ir(ir)
    return ir


def ir_from_smiles(smiles: str, prefix: str = "a") -> ChemIR:
    """Parse an isomeric SMILES string into verified ChemIR."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES: {smiles!r}")
    ir = ir_from_rdkit(mol, prefix=prefix)
    ir.provenance = {"source": "smiles", "smiles": smiles}
    return ir


def verify_ir(ir: ChemIR) -> Dict[str, Any]:
    """Verify structural validity and compute formula, HRMS masses, InChIKey, and CIP table."""
    issues = list(ir.issues)
    if ir.has_non_closed_shell_features():
        formula_counts: Dict[str, int] = {}
        for a in ir.atoms:
            formula_counts[a.element] = formula_counts.get(a.element, 0) + 1
        ir.identity = {
            "mode": "non_closed_shell",
            "atom_counts": formula_counts,
            "net_charge": sum(a.charge for a in ir.atoms),
            "total_radicals": sum(a.radical for a in ir.atoms),
        }
        return {
            "ok": not any(i.get("level") == "error" for i in issues),
            "identity": ir.identity,
            "chiral_table": [],
            "issues": issues,
        }

    try:
        mol, id_to_idx = ir_to_rdkit(ir)
    except Exception as exc:
        issues.append({"level": "error", "code": "RDKIT_SANITIZE_FAIL", "detail": str(exc)})
        return {"ok": False, "identity": {}, "chiral_table": [], "issues": issues}

    idx_to_id = {v: k for k, v in id_to_idx.items()}
    formula = rdMolDescriptors.CalcMolFormula(mol)
    exact_mass = float(Descriptors.ExactMolWt(mol))
    smiles = Chem.MolToSmiles(mol, isomericSmiles=True)
    inchikey = Chem.MolToInchiKey(mol)
    ring_count = rdMolDescriptors.CalcNumRings(mol)
    centers = Chem.FindMolChiralCenters(mol, force=True, includeUnassigned=True, includeCIP=True)
    chiral_table = [{"atom_id": idx_to_id[idx], "cip": val} for idx, val in centers]
    unassigned = [c["atom_id"] for c in chiral_table if c["cip"] == "?"]
    if unassigned:
        issues.append(
            {
                "level": "warning",
                "code": "UNASSIGNED_STEREOCENTER",
                "detail": f"Chiral centers without defined stereo: {unassigned}",
                "atoms": unassigned,
            }
        )

    ir.identity = {
        "mode": "closed_shell",
        "formula": formula,
        "exact_mass": round(exact_mass, 6),
        "mh_plus": round(exact_mass + PROTON_MASS, 5),
        "mna_plus": round(exact_mass + NA_ION_MASS, 5),
        "inchikey": inchikey,
        "smiles": smiles,
        "rings": ring_count,
        "stereo_complete": len(unassigned) == 0,
        "chiral_centers": chiral_table,
    }
    return {
        "ok": not any(i.get("level") == "error" for i in issues),
        "identity": ir.identity,
        "chiral_table": chiral_table,
        "issues": issues,
    }
