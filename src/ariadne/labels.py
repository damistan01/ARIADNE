"""Readable residue labels for reports: "Tyr143", "HD2 66", "heme 925".

A residue name glued to its number is ambiguous for non-standard residues:
"HD266" could be residue 266 of HD2 or residue 66 of HD2 ... so only the
standard amino acids (and their usual AMBER protonation and terminal variants)
are glued; every other name keeps a space before its number. Aliases, given by
the user as RESNAME=LABEL, rename residues for display only; an alias that is a
standard three-letter code ("His") is glued like one.
"""

from __future__ import annotations

__all__ = ["AMINO", "parse_aliases", "residue_label"]

_STANDARD = ("ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
             "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL")
_VARIANTS = {"HID": "HIS", "HIE": "HIS", "HIP": "HIS", "HSD": "HIS", "HSE": "HIS",
             "HSP": "HIS", "CYX": "CYS", "CYM": "CYS", "ASH": "ASP", "GLH": "GLU",
             "LYN": "LYS"}
AMINO = {name: name.title() for name in _STANDARD}
AMINO.update({v: AMINO[s] for v, s in _VARIANTS.items()})
# AMBER terminal residues: NALA, CTYR, ...
AMINO.update({p + name: AMINO[name] for p in ("N", "C") for name in _STANDARD})
_GLUED = set(AMINO.values())


def parse_aliases(items: list[str] | None) -> dict[str, str]:
    """RESNAME=LABEL strings to a dict; raises ValueError on a malformed item."""
    out: dict[str, str] = {}
    for item in items or []:
        name, sep, label = item.partition("=")
        name, label = name.strip(), label.strip()
        if not sep or not name or not label:
            raise ValueError(f"alias {item!r} is not RESNAME=LABEL")
        out[name] = label
    return out


def residue_label(resname: str, resid: int, aliases: dict[str, str]) -> str:
    name = aliases.get(resname, AMINO.get(resname, resname))
    return f"{name}{resid}" if name in _GLUED else f"{name} {resid}"
