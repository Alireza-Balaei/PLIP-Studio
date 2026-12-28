#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
PLIP Studio v2
==============

Protein-ligand interaction analysis with GUARANTEED PyMOL session export.

Pipeline:
  1. Input: protein + ligand (separate files) OR one complex PDB.
  2. Ligand converted to PDB via OpenBabel if needed.
  3. Complex normalized (ligand forced to HETATM, waters/buffers handled).
  4. PLIP analyses the complex  ->  XML report.
  5. A dedicated headless PyMOL script reads the XML and builds a .pse
     showing the ligand + binding site + every interaction as coloured
     dashed lines.  This bypasses PLIP's own PyMOL visualizer which
     crashes on many docking outputs.

Icon:
  Put a file named `icon.png` next to this script.  It is used as the
  window icon, the taskbar icon (on Windows via AppUserModelID) and the
  icon for every dialog and crash window.

Output (in a fresh per-run folder):
    <name>_complex.pdb
    <name>.pse                       <-- open in PyMOL
    <name>.xml / <name>.txt          <-- PLIP reports
    <name>_interactions.csv
    <name>_binding_site_residues.csv
    <name>_ligand_properties.csv
    run_summary.txt
    PLIPStudio_LOG.txt

Requirements (same interpreter that runs this script):
    pip install plip openbabel lxml pymol-open-source
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import queue
import re
import shutil
import subprocess
import sys
import threading
import time
import traceback
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Callable, Dict, List, Optional, Tuple

# ---------------------------------------------------------------------------
#  Constants
# ---------------------------------------------------------------------------

APP_NAME = "PLIP Studio"
VERSION  = "2.1.0"
APP_ID   = "PLIPStudio.App.2"     # AppUserModelID (Windows taskbar grouping)
ICON_NAME = "icon.png"

LIGAND_EXTS  = (".pdb", ".ent", ".pdbqt", ".mol2", ".sdf", ".mol")
# NOTE: mmCIF is deliberately NOT accepted - the fixed-column PDB parser below
# cannot read mmCIF's token-based syntax, so accepting it would silently parse
# nothing.  Use a .pdb/.ent file instead.
PROTEIN_EXTS = (".pdb", ".ent")

WATER_CODES = {"HOH", "WAT", "DOD", "H2O", "SOL", "TIP", "TIP3"}

# Metal ions are cofactors / catalytic centres: they are NEVER stripped (even
# with waters removed) and are always treated as receptor context, so that
# PLIP metal-complex detection keeps working by default.
METAL_IONS = {
    "NA", "K", "MG", "CA", "MN", "FE", "FE2", "CO", "NI", "CU", "ZN", "CD",
    "HG", "PB", "BA", "SR", "LI", "CS", "RB", "AL", "SE", "VO", "ND", "EU",
}

# Non-metal crystallization buffers / additives (stripped unless waters kept).
# BEN (benzamidine) is a real ligand and ACE is a peptide cap, so both are
# removed from this set (see CAPPING_RESIDUES).
COMMON_BUFFERS = {
    "SO4", "PO4", "GOL", "EDO", "PEG", "PG4", "P6G", "DMS", "TRS", "MES",
    "EPE", "CIT", "ACT", "ACY", "FMT", "IMD", "BME", "DTT", "URE", "MPD",
    "IOD", "CL", "BR", "NH4", "NO3", "SCN", "TAR", "MLI", "EOH", "MOH",
    "IPA", "BU1", "CAC",
}

# Protonation-state variants of standard residues -> mapped to the standard
# code so they are NOT mis-classified as ligands.
PROTONATION_VARIANTS = {
    "HID": "HIS", "HIE": "HIS", "HIP": "HIS",
    "HSD": "HIS", "HSE": "HIS", "HSP": "HIS",
    "CYX": "CYS", "CYM": "CYS",
    "ASH": "ASP", "ASPP": "ASP",
    "GLH": "GLU", "LYN": "LYS",
}

# Peptide-terminal capping groups - receptor context, not ligands, not stripped.
CAPPING_RESIDUES = {"NME", "NMA", "ACE", "ACEN", "NH2", "NH3"}

STANDARD_AA = {
    "ALA","ARG","ASN","ASP","CYS","GLN","GLU","GLY","HIS","ILE","LEU",
    "LYS","MET","PHE","PRO","SER","THR","TRP","TYR","VAL","MSE","SEC","PYL",
}
STANDARD_NT = {"DA","DT","DC","DG","DU","A","U","C","G","I"}

INTERACTION_TYPES = [
    ("hydrophobic_interactions",  "Hydrophobic"),
    ("hydrogen_bonds",            "HydrogenBond"),
    ("water_bridges",             "WaterBridge"),
    ("salt_bridges",              "SaltBridge"),
    ("pi_stacks",                 "PiStacking"),
    ("pi_cation_interactions",    "PiCation"),
    ("halogen_bonds",             "HalogenBond"),
    ("metal_complexes",           "MetalComplex"),
]

CRASH_LOG = "PLIPSTUDIO_CRASH.txt"

# ---------------------------------------------------------------------------
#  Icon helpers  (window + taskbar icon from icon.png next to this script)
# ---------------------------------------------------------------------------

_ICON_REF = None   # keep a strong reference so Tk cannot GC the PhotoImage


def _icon_path() -> Optional[Path]:
    """Locate icon.png next to this script (or in cwd as fallback)."""
    here = Path(__file__).resolve().parent
    for cand in (here / ICON_NAME, Path.cwd() / ICON_NAME):
        if cand.is_file():
            return cand
    return None


def _set_windows_appid(appid: str = APP_ID) -> None:
    """
    Windows groups taskbar buttons by AppUserModelID.  Calling this BEFORE
    creating the first tk.Tk() makes the OS use our icon.png for the taskbar
    button instead of the generic python.exe icon.
    """
    if sys.platform != "win32":
        return
    try:
        import ctypes
        ctypes.windll.shell32.SetCurrentProcessExplicitAppUserModelID(appid)
    except Exception:
        pass


def _apply_icon(window) -> None:
    """
    Set the window icon from icon.png.  Tk >= 8.6 supports PNG directly.
    Keeps the PhotoImage alive in a module-level global so that it is not
    garbage-collected before the window is shown.  Falls back to a sibling
    icon.ico on Windows if PNG loading fails for any reason.
    """
    global _ICON_REF
    p = _icon_path()
    if p is None:
        return
    try:
        img = tk.PhotoImage(file=str(p))
        _ICON_REF = img                     # <- critical: keep a reference
        window.iconphoto(True, img)         # True = default for all Toplevels
        return
    except Exception:
        pass
    ico = p.with_suffix(".ico")
    if ico.is_file():
        try:
            window.iconbitmap(default=str(ico))
        except Exception:
            pass


# ---------------------------------------------------------------------------
#  Headless PyMOL script that builds the .pse from PLIP's XML
# ---------------------------------------------------------------------------

PSE_SCRIPT = r'''# -*- coding: utf-8 -*-
"""Build a PLIP-style PyMOL session from a complex PDB + PLIP XML report."""
import json
import sys
import xml.etree.ElementTree as ET


def _coo(elem):
    """Return [x, y, z] from a coordinate element, or None if *elem* is
    None or any of x/y/z is missing/unparseable."""
    if elem is None:
        return None
    vals = []
    for t in ("x", "y", "z"):
        e = elem.find(t)
        if e is None or e.text is None:
            return None
        try:
            vals.append(float(e.text))
        except ValueError:
            return None
    return vals


def main(cfg_path):
    cfg = json.load(open(cfg_path, encoding="utf-8"))

    import pymol
    pymol.finish_launching(["pymol", "-c", "-q", "-i"])
    from pymol import cmd

    cmd.load(cfg["complex"], "complex")
    keep_waters = bool(cfg.get("keep_waters"))
    if not keep_waters:
        cmd.remove("solvent")
    cmd.hide("everything", "all")

    # show the protein as a cartoon so it is visible (hiding everything
    # above would otherwise leave the protein invisible)
    cmd.show("cartoon", "complex and not ligand and not solvent")
    cmd.color("gray70", "complex and not ligand and not solvent and elem C")
    # show metal cofactors as spheres (element-based, not resname-based) so
    # metal complexes are visually obvious
    cmd.show("sphere", "complex and elem ZN, FE, MG, MN, CU, NI, CO, CD, "
                       "HG, NA, K, CA, AL, LI, PB, BA, SR, CS, RB, SE, VO")
    cmd.color("violetpurple", "complex and elem ZN, FE, MG, MN, CU, NI, CO, "
                              "CD, HG, NA, K, CA, AL, LI, PB, BA, SR, CS, RB, SE, VO")

    cmd.set("dash_gap",    0.20)
    cmd.set("dash_width",  2.8)
    cmd.set("dash_length", 0.40)
    cmd.set("dash_radius", 0.06)
    cmd.bg_color("white")
    cmd.set("ray_opaque_background", 0)
    cmd.set("cartoon_transparency",  0.75)

    STYLE = {
        "hydrogen_bonds":           ("HBond",        "blue"),
        "hydrophobic_interactions": ("Hydrophobic",  "gray50"),
        "halogen_bonds":            ("HalogenBond",  "teal"),
        "pi_stacks":                ("PiStack",      "magenta"),
        "pi_cation_interactions":   ("PiCation",     "orange"),
        "salt_bridges":             ("SaltBridge",   "yellow"),
        "water_bridges":            ("WaterBridge",  "lightblue"),
        "metal_complexes":          ("MetalComplex", "violetpurple"),
    }

    root = ET.parse(cfg["xml"]).getroot()

    dash_objs, ref_objs = [], []
    counter = 0
    have_ligand = False

    for bs in root.findall("bindingsite"):
        ident  = bs.find("identifiers")
        if ident is None:
            continue
        hetid  = (ident.findtext("hetid")    or "").strip()
        chain  = (ident.findtext("chain")    or "").strip()
        pos    = (ident.findtext("position") or "").strip()
        if not hetid or not pos:
            continue

        # --- ligand selection -------------------------------------------
        # Select by hetid (+chain) so multi-residue ligands are fully captured.
        # For composite ligands PLIP lists every fragment under <members>;
        # select all member hetids (not just the primary) so the whole
        # composite is highlighted, and accumulate across binding sites.
        member_sels = []
        members = ident.find("members")
        if members is not None:
            for mem in members.findall("member"):
                mtxt = (mem.text or "").strip()
                if not mtxt:
                    continue
                parts = mtxt.split(":")
                m_het = parts[0].strip() if parts else ""
                m_ch  = parts[1].strip() if len(parts) > 1 else ""
                if not m_het:
                    continue
                if m_ch:
                    member_sels.append(f"resn {m_het} and chain {m_ch}")
                else:
                    member_sels.append(f"resn {m_het}")
        if not member_sels:
            if chain:
                member_sels.append(f"resn {hetid} and chain {chain}")
            else:
                member_sels.append(f"resn {hetid}")
        sel = " or ".join(member_sels)
        try:
            if cmd.count_atoms("ligand") > 0:
                sel = f"ligand or ({sel})"
        except Exception:
            pass
        cmd.select("ligand", sel)
        try:
            if cmd.count_atoms("ligand") > 0:
                have_ligand = True
        except Exception:
            pass
        cmd.show("sticks", "ligand")
        cmd.color("orange", "ligand and elem C")
        for el, col in (("O","red"),("N","blue"),("S","yellow"),("P","orange"),
                        ("F","lightblue"),("CL","green"),("BR","brown"),
                        ("I","purple"),("H","white")):
            cmd.color(col, f"ligand and elem {el}")

        # --- binding-site (protein) selection, accumulated across sites --
        site_sels = []
        for res in bs.findall("./bs_residues/bs_residue"):
            if res.get("contact") != "True":
                continue
            txt = (res.text or "").strip()
            if len(txt) < 1:
                continue
            # PLIP emits bs_residue text as "<resnum><chain>" (resnum digits
            # followed by a single chain character, possibly empty).  A
            # trailing digit is ambiguous: it may be a blank chain (resnum
            # only) or a digit chain ID (e.g. "471" = resnum 47, chain "1").
            # Cover both interpretations so digit chain IDs are not missed.
            if txt[-1].isdigit():
                # blank-chain interpretation (resnum = whole string)
                site_sels.append(f"(resi {txt})")
                # digit-chain interpretation (last digit is the chain ID)
                if len(txt) > 1:
                    site_sels.append(f"(chain {txt[-1]} and resi {txt[:-1]})")
            else:
                num, ch = txt[:-1], txt[-1]
                if not num:
                    continue
                site_sels.append(f"(chain {ch} and resi {num})")
        if site_sels:
            site_sel = " or ".join(site_sels)
            try:
                if cmd.count_atoms("bsite") > 0:
                    site_sel = f"bsite or ({site_sel})"
            except Exception:
                pass
        else:
            site_sel = "byres (ligand around 4.5) and not ligand"
        cmd.select("bsite", site_sel)
        cmd.show("sticks", "bsite and not ligand")
        cmd.color("cyan", "bsite and elem C")
        for el, col in (("O","red"),("N","blue"),("S","yellow")):
            cmd.color(col, f"bsite and elem {el}")

        # show retained crystal waters so water bridges are interpretable
        if keep_waters:
            cmd.color("palecyan", "solvent")
            cmd.show("spheres", "solvent")

        inter = bs.find("interactions")
        if inter is None:
            continue

        for tag, (label, color) in STYLE.items():
            grp = inter.find(tag)
            if grp is None:
                continue
            for item in grp:
                # PLIP metal complexes carry metalcoo/targetcoo (not
                # ligcoo/protcoo) - draw them explicitly so they are visible.
                if tag == "metal_complexes":
                    metal = item.find("metalcoo")
                    target = item.find("targetcoo")
                    a, b = _coo(metal), _coo(target)
                    if a is None or b is None:
                        continue
                    counter += 1
                    n1, n2 = f"r{counter}a", f"r{counter}b"
                    cmd.pseudoatom(n1, pos=a)
                    cmd.pseudoatom(n2, pos=b)
                    obj = f"{label}_{counter:03d}"
                    cmd.distance(obj, n1, n2)
                    cmd.color(color, obj)
                    cmd.hide("everything", f"{n1} or {n2}")
                    dash_objs.append(obj)
                    ref_objs += [n1, n2]
                    continue

                lig   = item.find("ligcoo")
                prot  = item.find("protcoo")
                water = item.find("watercoo")
                if lig is None or prot is None:
                    continue

                la = _coo(lig)
                pa = _coo(prot)
                if la is None or pa is None:
                    continue
                counter += 1

                if water is not None:
                    wa = _coo(water)
                    if wa is None:
                        continue
                    n1, n2 = f"r{counter}a", f"r{counter}b"
                    n3, n4 = f"r{counter}c", f"r{counter}d"
                    for nm, p in ((n1, la), (n2, wa), (n3, wa), (n4, pa)):
                        cmd.pseudoatom(nm, pos=p)
                    o1 = f"{label}_{counter:03d}_1"
                    o2 = f"{label}_{counter:03d}_2"
                    cmd.distance(o1, n1, n2)
                    cmd.distance(o2, n3, n4)
                    cmd.color(color, o1)
                    cmd.color(color, o2)
                    cmd.hide("everything", f"{n1} or {n2} or {n3} or {n4}")
                    dash_objs += [o1, o2]
                    ref_objs  += [n1, n2, n3, n4]
                else:
                    n1, n2 = f"r{counter}a", f"r{counter}b"
                    cmd.pseudoatom(n1, pos=la)
                    cmd.pseudoatom(n2, pos=pa)
                    obj = f"{label}_{counter:03d}"
                    cmd.distance(obj, n1, n2)
                    cmd.color(color, obj)
                    cmd.hide("everything", f"{n1} or {n2}")
                    dash_objs.append(obj)
                    ref_objs += [n1, n2]

    if dash_objs:
        cmd.group("Interactions", " ".join(dash_objs))
    if ref_objs:
        cmd.group("RefPoints", " ".join(ref_objs))
        cmd.disable("RefPoints")

    # label each interaction group so the scene is self-explanatory
    for tag, (label, color) in STYLE.items():
        try:
            cmd.label(f"{label}", f"({label})")
            cmd.color(color, f"{label}")
            cmd.show("labels", f"{label}")
            cmd.set("label_size", 12, f"{label}")
        except Exception:
            pass

    try:
        cmd.orient("complex")
    except Exception:
        pass
    # frame the view on the ligand when one was found; an empty complex with
    # no ligand has nothing meaningful to center/zoom, so skip it (avoids a
    # zoom-to-nothing or crash on empty input)
    if have_ligand:
        cmd.center("ligand")
        cmd.zoom("ligand", 8)
    try:
        cmd.hide("labels", "RefPoints")
    except Exception:
        pass

    cmd.save(cfg["out"])
    print("PSE_SAVED " + cfg["out"])


if __name__ == "__main__":
    main(sys.argv[1])
'''


# ---------------------------------------------------------------------------
#  Small helpers
# ---------------------------------------------------------------------------

def now_ts() -> str:
    return datetime.now().strftime("%Y%m%d_%H%M%S")


def human_time() -> str:
    return datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def clock() -> str:
    return datetime.now().strftime("%H:%M:%S")


def _python_exe() -> str:
    """Return python.exe (not pythonw.exe) so subprocesses have a console."""
    exe = sys.executable
    if exe.lower().endswith("pythonw.exe"):
        cand = exe[:-len("w.exe")] + ".exe"
        if os.path.exists(cand):
            return cand
    return exe


def _sanitize_runname(name: str) -> str:
    """Make a user-supplied run name safe to use as a single path component.

    Drops any path components (so ``../evil`` and ``a/b`` cannot escape the
    output folder or create sub-directories), strips leading dots, and removes
    characters that are illegal in Windows file names (``: * ? " < > |``).
    """
    if not name:
        return ""
    name = name.replace("\\", "/")
    name = name.split("/")[-1]          # take the basename only
    name = name.lstrip(".")             # drop leading dots (.., .hidden)
    # strip characters illegal in Windows file names
    name = "".join(ch for ch in name if ch not in ':*?"<>|')
    if not name or name == "_":
        return ""
    return name[:80]


# ---------------------------------------------------------------------------
#  PDB parsing
# ---------------------------------------------------------------------------

@dataclass
class HetGroup:
    code: str
    chain: str
    resnum: int
    natoms: int = 0
    nheavy: int = 0
    has_h: bool = False

    @property
    def label(self) -> str:
        return f"{self.code}:{self.chain or '-'}:{self.resnum}"


def _parse_atom(line: str) -> Optional[dict]:
    if len(line) < 54 or not line.startswith(("ATOM", "HETATM")):
        return None
    rec = {
        "record":  line[0:6].strip(),
        "serial":  line[6:11].strip(),
        "name":    line[12:16].strip(),
        "altloc":  line[16:17],
        "resname": line[17:20].strip(),
        "chain":   line[21:22].strip(),
        "resseq":  line[22:26].strip(),
        "x":       line[30:38].strip(),
        "y":       line[38:46].strip(),
        "z":       line[46:54].strip(),
        "element": line[76:78].strip() if len(line) >= 77 else "",
    }
    try:
        rec["resnum"] = int(rec["resseq"])
    except ValueError:
        return None
    return rec


def canonical_residue(code: str) -> str:
    """Map a protonation-variant residue code to its standard equivalent."""
    return PROTONATION_VARIANTS.get(code.upper(), code.upper())


def is_receptor_code(code: str, extra: Optional[set] = None) -> bool:
    """True if a residue code is receptor context (standard residue, cap,
    metal ion, or a MODRES-declared modified residue) and thus NOT a ligand.
    *extra* is an optional set of MODRES-declared modified-residue codes."""
    c = canonical_residue(code)
    if c in STANDARD_AA or c in STANDARD_NT:
        return True
    up = code.upper()
    return (up in CAPPING_RESIDUES or up in METAL_IONS
            or (extra is not None and up in extra))


def _set_chain(line: str, chain: str) -> str:
    """Return *line* with column 21 (chain ID) set to a single character."""
    if len(line) < 22:
        line = line.ljust(22)
    return line[:21] + (chain or "A") + line[22:]


def _set_resname(line: str, code: str) -> str:
    """Return *line* with columns 17-20 (residue name) set to *code*.

    The PDB residue-name field is exactly 3 characters (columns 18-20,
    1-indexed), so *code* is truncated to 3 chars - a 4-character code such
    as ``ACEN``/``TIP3``/``ASPP`` would otherwise shift every subsequent
    column left by one and corrupt the line.
    """
    if len(line) < 20:
        line = line.ljust(20)
    return line[:17] + f"{code[:3]:>3s}" + line[20:]


def _element(rec: dict, is_std_aa: bool = False) -> str:
    """Infer the element symbol from the element column, falling back to the
    atom name.  For standard residues the first alphabetic character is the
    element (so CA alpha-carbon -> C, CD1 -> C, NE2 -> N, OD1 -> O); a leading
    digit means the element is the following character (1HB -> H).  This avoids
    CA being read as calcium, CD1 as cadmium, HG11 as mercury, etc.

    For ligand (non-standard) atoms the same first-letter rule applies, *except*
    that a name beginning with a halogen (CL, BR) is a genuine two-letter
    element.  Using the two-letter regex unconditionally for ligands would turn
    a ligand alpha-carbon (CA) into calcium, CD1 into cadmium and NE2 into
    neon - all wrong."""
    if rec["element"]:
        return rec["element"].upper()
    name = rec["name"]
    m = re.match(r"^\d*([A-Za-z])", name)
    if not m:
        return ""
    first = m.group(1).upper()
    if first == "H":
        return "H"                       # hydrogen (incl. digit-prefixed 1HB)
    if is_std_aa:
        return first                      # CA->C, CD1->C, NE2->N, OD1->O
    # ligand atoms: halogens CL/BR are real two-letter elements; everything
    # else takes the first letter (CA->C, CD1->C, NE2->N, not Ca/Cd/Ne)
    m2 = re.match(r"^\d*([A-Za-z]{2})", name)
    if m2 and m2.group(1).upper() in ("CL", "BR"):
        return m2.group(1).upper()
    return first


def scan_het_groups(path: Path) -> List[HetGroup]:
    with open(path, "r", encoding="utf-8-sig", errors="replace") as fh:
        raw_lines = [ln.rstrip("\n") for ln in fh]
    modres_codes = _collect_modres(raw_lines)
    groups: Dict[Tuple[str, str, int], HetGroup] = {}
    in_model = False
    for line in raw_lines:
        # keep only the first model of a multi-model file (finding: scan
        # previously summed atoms across all NMR models)
        if line.startswith("MODEL"):
            if in_model or groups:
                break
            in_model = True
            continue
        rec = _parse_atom(line)
        if rec is None or rec["record"] != "HETATM":
            continue
        code = canonical_residue(rec["resname"])
        # receptor context (standard residue, cap, metal, modified residue)
        # and crystallization buffers are never ligand groups.  MODRES codes
        # are passed in so declared modified residues are not mis-scanned as
        # ligands (matches normalize_complex / build_complex behaviour).
        if (is_receptor_code(rec["resname"], modres_codes)
                or code.upper() in COMMON_BUFFERS):
            continue
        key = (code, rec["chain"], rec["resnum"])
        g = groups.setdefault(key, HetGroup(*key))
        g.natoms += 1
        if _element(rec) == "H":
            g.has_h = True
        else:
            g.nheavy += 1
    return list(groups.values())


def detect_atom_ligands(path: Path) -> List[str]:
    with open(path, "r", encoding="utf-8-sig", errors="replace") as fh:
        raw_lines = [ln.rstrip("\n") for ln in fh]
    modres_codes = _collect_modres(raw_lines)
    codes = set()
    in_model = False
    for line in raw_lines:
        if line.startswith("MODEL"):
            if in_model or codes:
                break
            in_model = True
            continue
        rec = _parse_atom(line)
        if rec and rec["record"] == "ATOM":
            c = canonical_residue(rec["resname"])
            if (not is_receptor_code(rec["resname"], modres_codes)
                    and c not in WATER_CODES):
                codes.add(c)
    return sorted(codes)


# ---------------------------------------------------------------------------
#  Ligand conversion
# ---------------------------------------------------------------------------

def convert_ligand_to_pdb(src: Path, dst: Path, add_h_ph: Optional[float],
                          log: Callable[[str, str], None]) -> None:
    infix = src.suffix.lower().lstrip(".")
    if infix == "ent":
        infix = "pdb"

    try:
        try:
            from openbabel import openbabel as ob
        except ImportError:
            import openbabel as ob  # type: ignore
        conv = ob.OBConversion()
        if not conv.SetInAndOutFormats(infix, "pdb"):
            raise ValueError(f"OpenBabel does not know format '{infix}'")
        mol = ob.OBMol()
        if not conv.ReadFile(mol, str(src)):
            raise ValueError(f"Cannot read ligand file: {src}")

        # 2D structures (SDF/MOL) must be brought to 3D before PLIP can use
        # them; otherwise they would be analysed as flat (z=0) geometry.
        if not mol.Has3D():
            try:
                ob.OBBuilder().Build(mol)
                log("Generated 3D coordinates for a 2D ligand structure", "INFO")
            except Exception as exc:
                raise RuntimeError(
                    f"Ligand file has no 3D coordinates and OpenBabel could "
                    f"not build them ({exc}). Provide a 3D-coordinate file.")
        # verify the build actually produced 3D coordinates (a silent failure
        # would leave a flat z=0 molecule that PLIP analyses as meaningless)
        if not mol.Has3D():
            raise RuntimeError(
                "Ligand file has no 3D coordinates and 3D coordinate "
                "generation did not succeed. Provide a 3D-coordinate file.")

        if add_h_ph:
            # AddHydrogens applies the requested pH (the addpolarH op alone
            # ignored it). Fall back to the op if the method is unavailable.
            try:
                mol.AddHydrogens(True, True, float(add_h_ph))
            except Exception:
                op = ob.OBOp.FindType("addpolarH")
                if op is None:
                    raise RuntimeError(
                        "OpenBabel 'addpolarH' operation is not available; "
                        "cannot add polar hydrogens.")
                op.Do(mol, str(add_h_ph))
            log(f"Added polar hydrogens at pH {add_h_ph}: {mol.NumAtoms()} atoms", "INFO")

        if not conv.WriteFile(mol, str(dst)):
            raise RuntimeError(f"OpenBabel failed to write PDB file: {dst}")
        log(f"Ligand converted to PDB: {dst.name}", "OK")
        return
    except ImportError:
        pass

    exe = shutil.which("obabel") or shutil.which("obabel.exe")
    if not exe:
        raise RuntimeError("OpenBabel not found. Run: pip install openbabel")
    cmd = [exe, str(src), "-O", str(dst)]
    if add_h_ph:
        cmd += ["-p", str(add_h_ph)]
    subprocess.run(cmd, check=True, capture_output=True, text=True)
    log(f"Ligand converted via obabel CLI: {dst.name}", "OK")


def _has_hydrogens(path: Path) -> bool:
    in_model = False
    with open(path, "r", encoding="utf-8-sig", errors="replace") as fh:
        for line in fh:
            if line.startswith("MODEL"):
                if in_model:
                    break
                in_model = True
                continue
            rec = _parse_atom(line)
            if rec and _element(rec, is_std_aa=rec["record"] == "ATOM") == "H":
                return True
    return False


# ---------------------------------------------------------------------------
#  Complex normalization
# ---------------------------------------------------------------------------

def _collect_modres(raw_lines: List[str]) -> set:
    """Return the set of MODRES-declared modified-residue codes in *raw_lines*.

    Per the wwPDB MODRES record spec, the residue name occupies columns 8-10
    (1-indexed); the chain is column 12 and the sequence number is columns
    13-16.  We match ``MODRES`` followed by 1-3 alphanumeric characters so
    the resname is captured robustly across the variable whitespace seen in
    real files, and so alphanumeric modified-residue names (e.g. ``M3L``)
    are included - a ``[A-Za-z]{3}`` regex would silently drop them.
    """
    codes: set = set()
    for ln in raw_lines:
        if not ln.startswith("MODRES"):
            continue
        m = re.match(r"MODRES\s+([A-Za-z0-9]{1,3})", ln)
        if m:
            codes.add(m.group(1).upper())
    return codes


def normalize_complex(src: Path, dst: Path, remove_waters: bool,
                      log: Callable[[str, str], None]) -> List[HetGroup]:
    with open(src, "r", encoding="utf-8-sig", errors="replace") as fh:
        raw_lines = [ln.rstrip("\n") for ln in fh]
    modres_codes = _collect_modres(raw_lines)

    # Pre-scan chain IDs in use so blank-chain records can be assigned an
    # *unused* letter instead of colliding with an existing chain (previously
    # every blank-chain record was forced to "A", merging it into chain A).
    used_chains = {ln[21:22] for ln in raw_lines
                   if ln[:6].strip() in ("ATOM", "HETATM") and len(ln) >= 22
                   and ln[21:22].strip()}
    blank_chain = next((c for c in "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
                        if c not in used_chains), "A")

    out_lines: List[str] = []
    groups: Dict[Tuple[str, str, int], HetGroup] = {}
    n_fix = n_water = n_buf = n_skip = 0
    n_atom_lines = n_prot = 0
    in_model = False

    for line in raw_lines:
        # preserve modified-residue / linkage records verbatim (so --keepmod
        # has the metadata it needs)
        if line.startswith(("MODRES", "LINK")):
            out_lines.append(line)
            continue
        # keep only the first model of a multi-model (e.g. NMR) file
        if line.startswith("MODEL"):
            if in_model or n_atom_lines:
                break
            in_model = True
            continue
        rec = _parse_atom(line)
        if rec is None:
            if line.startswith(("ATOM", "HETATM")):
                n_skip += 1          # truncated / bad-resnum atom line
            continue
        n_atom_lines += 1
        code = rec["resname"].upper()
        canon = canonical_residue(code)
        is_water  = code in WATER_CODES
        is_metal  = code in METAL_IONS
        is_buffer = code in COMMON_BUFFERS
        is_cap    = code in CAPPING_RESIDUES
        is_std    = canon in STANDARD_AA or canon in STANDARD_NT
        is_modres = code in modres_codes
        receptor  = is_std or is_cap or is_metal or is_modres

        # validate coordinates (mirrors build_complex); malformed coordinates
        # are skipped rather than emitted verbatim
        bad_coord = False
        for ckey in ("x", "y", "z"):
            try:
                float(rec[ckey])
            except ValueError:
                bad_coord = True
                break
        if bad_coord:
            n_skip += 1
            log(f"Skipped atom with bad coordinates: "
                f"{rec['name']} {code} {rec['chain'] or '-'}{rec['resnum']}", "WARN")
            continue

        if is_water:
            if remove_waters:
                n_water += 1
                continue
            # kept waters: normalise to HOH and force HETATM so PLIP/PyMOL
            # recognise them as solvent (an ATOM-record water would be treated
            # as protein by PLIP and never detected as a water bridge)
            wline = _set_resname(line, "HOH")
            if rec["record"] == "ATOM":
                wline = "HETATM" + wline[6:]
                n_fix += 1
            out_lines.append(wline)
            continue

        if is_buffer and remove_waters:
            n_buf += 1
            continue
        # metal ions and caps are ALWAYS kept (receptor / cofactor context)

        newline = line
        if canon != code:                      # protonation-variant rename
            newline = _set_resname(newline, canon)
            code = canon
        if not rec["chain"]:                   # blank chain -> assign a letter
            newline = _set_chain(newline, blank_chain)

        # ligand records stored as ATOM are rewritten to HETATM
        if not receptor and rec["record"] == "ATOM":
            newline = "HETATM" + newline[6:]
            n_fix += 1

        if rec["record"] == "ATOM" and receptor:
            n_prot += 1

        if not receptor and code not in COMMON_BUFFERS:
            chain = rec["chain"] or blank_chain
            key = (code, chain, rec["resnum"])
            g = groups.setdefault(key, HetGroup(code, chain, rec["resnum"]))
            g.natoms += 1
            if _element(rec, is_std_aa=is_std) == "H":
                g.has_h = True
            else:
                g.nheavy += 1
        out_lines.append(newline)

    if n_prot == 0:
        raise RuntimeError(
            "The complex file contains no protein (ATOM) records.\n"
            "PLIP needs a protein to analyse; check the input file.")

    out_lines.append("END")
    dst.write_text("\n".join(out_lines) + "\n", encoding="utf-8")

    if n_skip:
        log(f"Skipped {n_skip} malformed/truncated atom line(s)", "WARN")
    if n_fix:
        log(f"Rewrote {n_fix} ligand records from ATOM to HETATM", "OK")
    if n_water or n_buf:
        log(f"Removed {n_water} waters and {n_buf} buffer records", "INFO")
    log(f"Complex normalized: {dst.name}", "OK")
    return list(groups.values())


def build_complex(protein: Path, ligand: Path, out: Path,
                  remove_waters: bool, log: Callable[[str, str], None]) -> List[HetGroup]:
    with open(protein, "r", encoding="utf-8-sig", errors="replace") as fh:
        raw_lines = [ln.rstrip("\n") for ln in fh]
    modres_codes = _collect_modres(raw_lines)

    prot_lines: List[str] = []
    max_resnum: Dict[str, int] = {}
    max_serial = 0
    n_water = n_buf = n_skip = n_fix = 0
    n_atom_lines = n_prot = 0
    in_model = False

    for line in raw_lines:
        if line.startswith(("MODRES", "LINK")):
            prot_lines.append(line)
            continue
        if line.startswith("MODEL"):
            if in_model or n_atom_lines:
                break
            in_model = True
            continue
        rec = _parse_atom(line)
        if rec is None:
            if line.startswith(("ATOM", "HETATM")):
                n_skip += 1
            continue
        n_atom_lines += 1
        code = rec["resname"].upper()
        canon = canonical_residue(code)
        chain = rec["chain"] or "A"
        is_water = code in WATER_CODES
        is_metal = code in METAL_IONS
        is_buf   = code in COMMON_BUFFERS
        is_cap   = code in CAPPING_RESIDUES
        is_std   = canon in STANDARD_AA or canon in STANDARD_NT
        is_modres = code in modres_codes
        receptor = is_std or is_cap or is_metal or is_modres

        # validate protein coordinates (previously unchecked -> malformed
        # coordinates were emitted verbatim)
        bad_coord = False
        for ckey in ("x", "y", "z"):
            try:
                float(rec[ckey])
            except ValueError:
                bad_coord = True
                break
        if bad_coord:
            n_skip += 1
            log(f"Skipped protein atom with bad coordinates: "
                f"{rec['name']} {code} {chain}{rec['resnum']}", "WARN")
            continue

        if is_water:
            if remove_waters:
                n_water += 1
                continue
            # kept waters: normalise to HOH and force HETATM so PLIP/PyMOL
            # recognise them as solvent (an ATOM-record water would be treated
            # as protein by PLIP; non-HOH codes like WAT/SOL/TIP/H2O/DOD are
            # renamed to HOH so they are detected as water bridges)
            wline = _set_resname(line, "HOH")
            if rec["record"] == "ATOM":
                wline = "HETATM" + wline[6:]
                n_fix += 1
            if not rec["chain"]:
                wline = _set_chain(wline, "A")
            prot_lines.append(wline)
            max_resnum[chain] = max(max_resnum.get(chain, 0), rec["resnum"])
            if rec["serial"].isdigit():
                max_serial = max(max_serial, int(rec["serial"]))
            continue
        if is_buf and remove_waters:
            n_buf += 1
            continue
        # metals and caps are always kept (receptor / cofactor context)

        newline = line
        if canon != code:                      # protonation-variant rename
            newline = _set_resname(newline, canon)
            code = canon
        if not rec["chain"]:                   # blank chain -> assign a letter
            newline = _set_chain(newline, "A")

        prot_lines.append(newline)
        max_resnum[chain] = max(max_resnum.get(chain, 0), rec["resnum"])
        if rec["serial"].isdigit():
            max_serial = max(max_serial, int(rec["serial"]))
        if rec["record"] == "ATOM" and receptor:
            n_prot += 1

    if n_prot == 0:
        raise RuntimeError(
            "The protein file contains no protein (ATOM) records.\n"
            "PLIP needs a protein to analyse; check the input file.")

    lig_recs: List[dict] = []
    with open(ligand, "r", encoding="utf-8-sig", errors="replace") as fh:
        for line in fh:
            # keep only the first model of a multi-model ligand file
            if line.startswith("MODEL"):
                if lig_recs:
                    break
                continue
            rec = _parse_atom(line)
            if rec is None:
                continue
            # waters are never part of the ligand
            if rec["resname"].upper() in WATER_CODES:
                continue
            # we rebuild the ligand line from these fields, so validate them
            for ckey in ("x", "y", "z"):
                try:
                    float(rec[ckey])
                except ValueError:
                    raise RuntimeError(
                        f"Ligand file has malformed coordinates for "
                        f"{rec['name']} {rec['resname']} "
                        f"{rec['chain']}{rec['resnum']}: "
                        f"{rec[ckey]!r}")
            lig_recs.append(rec)
    if not lig_recs:
        raise RuntimeError("Ligand file contains no ATOM/HETATM records.")

    lig_chains = sorted({r["chain"] for r in lig_recs if r["chain"]})
    target_chain = lig_chains[0] if lig_chains else "L"
    n_lig_res = len({(r["resname"], r["chain"], r["resnum"]) for r in lig_recs})
    # ensure the ligand's full residue range fits within 4 digits
    if target_chain in max_resnum and max_resnum[target_chain] + n_lig_res > 9999:
        for cand in "LXYZ":
            if cand not in max_resnum:
                target_chain = cand
                break

    start = max_resnum.get(target_chain, 0) + 1
    if start + n_lig_res - 1 > 9999:
        for cand in "LXYZ":
            if cand not in max_resnum:
                target_chain, start = cand, 1
                break
        else:
            raise RuntimeError(
                "No free residue numbering space for the ligand: every "
                "candidate chain is near the 9999 residue limit.")

    remap: Dict[Tuple[str, str, int], int] = {}
    nxt = start
    for r in lig_recs:
        key = (r["resname"], r["chain"], r["resnum"])
        if key not in remap:
            remap[key] = nxt
            nxt += 1

    out_lines = list(prot_lines)
    lig_max = max([int(r["serial"]) for r in lig_recs if r["serial"].isdigit()] or [0])
    serial = max(max_serial, lig_max) + 1
    # PDB serial field is 5 columns; refuse to emit malformed output instead
    # of silently shifting every column past 99999.
    if serial + len(lig_recs) - 1 > 99999:
        raise RuntimeError(
            "Complex too large: ligand atom serial numbers would exceed the "
            "5-digit PDB limit (99999).")

    written: Dict[Tuple[str, str, int], HetGroup] = {}
    for r in lig_recs:
        newnum = remap[(r["resname"], r["chain"], r["resnum"])]
        el = _element(r)
        name = r["name"] if len(r["name"]) == 4 else " " + r["name"]
        line = (
            f"HETATM{serial:>5} {name:<4.4s}{r['altloc'] or ' '}"
            f"{r['resname']:>3s} {target_chain}{newnum:>4d}    "
            f"{r['x']:>8s}{r['y']:>8s}{r['z']:>8s}"
            f"{1.0:>6.2f}{0.0:>6.2f}          {el:>2s}"
        )
        out_lines.append(line)
        g = written.setdefault((r["resname"], target_chain, newnum),
                               HetGroup(r["resname"], target_chain, newnum))
        g.natoms += 1
        if el != "H":
            g.nheavy += 1
        else:
            g.has_h = True
        serial += 1

    out_lines.append("END")
    out.write_text("\n".join(out_lines) + "\n", encoding="utf-8")

    extra = f", removed {n_water} waters and {n_buf} buffers" if (n_water or n_buf) else ""
    fix_extra = f", rewrote {n_fix} record(s) to HETATM" if n_fix else ""
    log(f"Built complex: {out.name} ({len(prot_lines)} protein + "
        f"{len(lig_recs)} ligand records{extra}{fix_extra})", "OK")
    log("Ligands in complex: " + ", ".join(g.label for g in written.values()), "INFO")
    return list(written.values())


# ---------------------------------------------------------------------------
#  PLIP XML -> CSV tables
# ---------------------------------------------------------------------------

def _flatten(elem) -> Dict[str, str]:
    row: Dict[str, str] = {}
    for child in elem:
        if len(child):
            row[child.tag] = ";".join((c.text or "").strip() for c in child)
        else:
            row[child.tag] = (child.text or "").strip()
    return row


def xml_to_tables(xml_path: Path, runname: str,
                  log: Callable[[str, str], None]) -> Dict[str, object]:
    import xml.etree.ElementTree as ET

    root = ET.parse(str(xml_path)).getroot()
    sites: List[dict] = []
    inter_rows: List[Dict[str, str]] = []
    bs_rows: List[Dict[str, str]] = []
    lig_rows: List[Dict[str, str]] = []

    for bs in root.findall("bindingsite"):
        ident = bs.find("identifiers")

        def get(tag: str) -> str:
            return (ident.findtext(tag) or "").strip() if ident is not None else ""

        site = {
            "hetid":    get("hetid"),
            "chain":    get("chain"),
            "position": get("position"),
            "longname": get("longname"),
            "smiles":   get("smiles"),
            "inchikey": get("inchikey"),
            "counts":   {},
        }
        props = bs.find("lig_properties")
        prop_map = {p.tag: (p.text or "").strip() for p in props} if props is not None else {}
        site.update(prop_map)
        # unique Site label: longname (or hetid) combined with chain:position
        # so that multiple copies / binding sites of the same ligand are
        # distinguishable (longname alone is not unique across sites)
        site_label = f"{site['longname'] or site['hetid']}:{site['chain']}:{site['position']}"
        lig_rows.append({
            "Site":    site_label,
            "HETID":   site["hetid"],
            "Chain":   site["chain"],
            "ResNum":  site["position"],
            "SMILES":  site["smiles"],
            "InChIKey":site["inchikey"],
            **prop_map,
        })

        for res in bs.findall("./bs_residues/bs_residue"):
            bs_rows.append({
                "Site":        site_label,
                "ResNum":      (res.text or "").strip(),
                "AA":          res.get("aa", ""),
                "Interacting": res.get("contact", ""),
                "MinDist_A":   res.get("min_dist", ""),
            })

        inter = bs.find("interactions")
        if inter is not None:
            for tag, pretty in INTERACTION_TYPES:
                grp = inter.find(tag)
                items = list(grp) if grp is not None else []
                site["counts"][pretty] = len(items)
                for it in items:
                    row = _flatten(it)
                    for coo in ("ligcoo", "protcoo", "watercoo",
                                "metalcoo", "targetcoo"):
                        row.pop(coo, None)
                    inter_rows.append({
                        "Site":            site_label,
                        "InteractionType": pretty,
                        **row,
                    })
        sites.append(site)

    def write_csv(rows, fname, fallback_cols):
        # always produce the file (header-only when there are no rows) so the
        # output set is consistent with the documented file list
        if rows:
            cols: List[str] = []
            for r in rows:
                for k in r:
                    if k not in cols:
                        cols.append(k)
        else:
            cols = list(fallback_cols)
        if not cols:
            return None
        p = xml_path.parent / fname
        with open(p, "w", newline="", encoding="utf-8-sig") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
            w.writeheader()
            w.writerows(rows)
        return p

    for rows, fname, fallback in (
            (inter_rows, f"{runname}_interactions.csv",
             ["Site", "InteractionType"]),
            (bs_rows,    f"{runname}_binding_site_residues.csv",
             ["Site", "ResNum", "AA", "Interacting", "MinDist_A"]),
            (lig_rows,   f"{runname}_ligand_properties.csv",
             ["Site", "HETID", "Chain", "ResNum", "SMILES", "InChIKey"])):
        f = write_csv(rows, fname, fallback)
        if f:
            log(f"CSV written: {f.name}", "OK")
    return {"sites": sites, "n_interactions": len(inter_rows)}


# ---------------------------------------------------------------------------
#  Run log
# ---------------------------------------------------------------------------

class RunLog:
    def __init__(self, gui_log: Callable[[str, str], None]):
        self._gui = gui_log
        self._fh = None
        self._path: Optional[Path] = None
        self._buffer: List[str] = []

    @property
    def path(self): return self._path

    def attach(self, run_dir: Path) -> Path:
        self._path = Path(run_dir) / "PLIPStudio_LOG.txt"
        self._fh = open(self._path, "a", encoding="utf-8")
        for line in self._buffer:
            self._fh.write(line + "\n")
        self._buffer = []
        self._fh.flush()
        return self._path

    def __call__(self, msg: str, level: str = "INFO"):
        line = f"[{clock()}] [{level:<4}] {msg}"
        if self._fh is not None:
            self._fh.write(line + "\n")
            self._fh.flush()
        else:
            self._buffer.append(line)
        self._gui(msg, level)

    def write_error(self, txt: str) -> Path:
        if self._fh is None:
            self._path = Path(__file__).resolve().parent / "PLIPStudio_LOG.txt"
            self._fh = open(self._path, "a", encoding="utf-8")
            for line in self._buffer:
                self._fh.write(line + "\n")
            self._buffer = []
        self._fh.write("\n" + "=" * 70 + f"\nERROR at {human_time()}\n" + txt +
                       "=" * 70 + "\n")
        self._fh.flush()
        return self._path

    def close(self):
        if self._fh is not None:
            try: self._fh.close()
            except OSError: pass
            self._fh = None


# ---------------------------------------------------------------------------
#  Pipeline
# ---------------------------------------------------------------------------

@dataclass
class Options:
    protein: Optional[Path] = None
    ligand:  Optional[Path] = None
    complex: Optional[Path] = None
    out_base: Optional[Path] = None
    runname: str = ""
    remove_waters: bool = True
    add_hydrogens: bool = True
    threads: int = 1
    keepmod: bool = False
    dnareceptor: bool = False


class Pipeline:
    def __init__(self, opts: Options, runlog: RunLog,
                 status: Callable[[str], None],
                 progress: Callable[[float], None],
                 cancel: threading.Event):
        self.opts = opts
        self.log = runlog
        self.status = status
        self.progress = progress
        self.cancel = cancel
        self.run_dir: Optional[Path] = None
        self.results: List[Path] = []
        self.summary: Optional[dict] = None
        self._proc: Optional[subprocess.Popen] = None

    def _check_cancel(self):
        if self.cancel.is_set():
            raise InterruptedError("Cancelled")

    def _run(self, cmd: List[str]) -> int:
        env = dict(os.environ)
        env["PYTHONIOENCODING"] = "utf-8"
        self.log("CMD> " + " ".join(f'"{c}"' if " " in c else c for c in cmd), "CMD")
        # check cancel before spawning the child so a cancel pressed during
        # the preceding CPU step does not start a subprocess we then have to
        # kill (and which could orphan output)
        if self.cancel.is_set():
            raise InterruptedError("Cancelled")
        flags = getattr(subprocess, "CREATE_NO_WINDOW", 0) if os.name == "nt" else 0
        proc = subprocess.Popen(cmd, env=env, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, text=True,
                                encoding="utf-8", errors="replace",
                                creationflags=flags)
        self._proc = proc
        assert proc.stdout is not None
        for line in proc.stdout:
            self.log(line.rstrip("\n"), "OUT")
            if self.cancel.is_set():
                proc.kill()
                raise InterruptedError("Cancelled")
        proc.wait()
        # a cancel may have arrived after the last output line (or the process
        # may have exited on its own); report it as cancelled, not as failure
        if self.cancel.is_set():
            raise InterruptedError("Cancelled")
        return proc.returncode

    def run(self) -> Path:
        o = self.opts
        if not o.out_base:
            raise RuntimeError("No output folder selected.")
        if o.threads < 1:
            raise RuntimeError("Thread count must be at least 1.")

        # validate input files BEFORE creating the output folder, so a bad
        # input does not leave an empty/partial output directory behind
        if o.complex:
            if not o.complex.exists():
                raise RuntimeError(f"Complex file does not exist: {o.complex}")
        else:
            if not o.protein or not o.ligand:
                raise RuntimeError("Both protein and ligand files are required.")
            for label, p in (("protein", o.protein), ("ligand", o.ligand)):
                if not p.exists():
                    raise RuntimeError(f"{label.capitalize()} file does not exist: {p}")

        base = Path(o.out_base)
        runname = _sanitize_runname(o.runname.strip()) or f"run_{now_ts()}"
        run_dir = base / runname
        n = 2
        while run_dir.exists():
            run_dir = base / f"{runname}_{n}"
            n += 1
        run_dir.mkdir(parents=True, exist_ok=True)
        self.run_dir = run_dir

        self.log.attach(run_dir)
        self.log(f"{APP_NAME} v{VERSION} started at {human_time()}", "INFO")
        self.log(f"python {sys.version.split()[0]} | exe: {_python_exe()}", "INFO")
        self.log(f"Output folder: {run_dir}", "INFO")

        # ---- 1. build complex ------------------------------------------
        self._check_cancel()
        self.status("Step 1/3: preparing complex ...")
        self.progress(0.05)

        if o.complex:
            raw = run_dir / f"{runname}_input_original.pdb"
            shutil.copy2(o.complex, raw)
            complex_pdb = run_dir / f"{runname}_complex.pdb"
            groups = normalize_complex(raw, complex_pdb, o.remove_waters, self.log)
            if not groups:
                raise RuntimeError(
                    "No non-standard residue (ligand) found in the complex file.\n"
                    "Make sure the ligand is stored as HETATM with a code like LIG.")
        else:
            if not o.protein or not o.ligand:
                raise RuntimeError("Both protein and ligand files are required.")
            lig_pdb = o.ligand
            if o.ligand.suffix.lower() not in (".pdb", ".ent"):
                lig_pdb = run_dir / f"{o.ligand.stem}_converted.pdb"
                # non-PDB formats can't be reliably probed for existing
                # hydrogens with the PDB parser; let OpenBabel add only the
                # missing polar hydrogens instead of guessing.
                ph = 7.4 if o.add_hydrogens else None
                convert_ligand_to_pdb(o.ligand, lig_pdb, ph, self.log)
            elif o.add_hydrogens and not _has_hydrogens(o.ligand):
                lig_pdb = run_dir / f"{o.ligand.stem}_protonated.pdb"
                convert_ligand_to_pdb(o.ligand, lig_pdb, 7.4, self.log)
            complex_pdb = run_dir / f"{runname}_complex.pdb"
            build_complex(o.protein, lig_pdb, complex_pdb, o.remove_waters, self.log)

        # ---- 2. run PLIP for analysis ----------------------------------
        self._check_cancel()
        self.status("Step 2/3: running PLIP analysis ...")
        self.progress(0.30)

        # Always run PLIP as a module of the *current* interpreter so the plip
        # version matches the one whose dependencies were checked (a `plip`
        # found on PATH could belong to a different Python).
        cmd = [_python_exe(), "-m", "plip.plipcmd"]

        cmd += ["-f", str(complex_pdb),
                "-o", str(run_dir) + os.sep,
                "--name", runname,
                "-x", "-t",
                "--maxthreads", str(o.threads)]
        # NOTE: --nohydro is deliberately NOT passed. The "Add polar hydrogens"
        # option controls ligand protonation via OpenBabel only; passing
        # --nohydro would also stop PLIP protonating the protein.
        if o.keepmod:           cmd.append("--keepmod")
        if o.dnareceptor:       cmd.append("--dnareceptor")

        rc = self._run(cmd)
        if rc != 0:
            raise RuntimeError(f"PLIP failed with exit code {rc}. See log.")

        xmls = sorted(run_dir.glob(f"{runname}.xml")) or sorted(run_dir.glob("*.xml"))
        if not xmls:
            raise RuntimeError("PLIP did not produce an XML report.")
        xml_path = xmls[0]
        self.log(f"PLIP XML report: {xml_path.name}", "OK")

        # ---- 3. build tables + PSE -------------------------------------
        self._check_cancel()
        self.status("Step 3/3: building PyMOL session and tables ...")
        self.progress(0.70)

        summary = xml_to_tables(xml_path, runname, self.log)
        self.summary = summary
        if summary["n_interactions"] == 0:
            self.log("PLIP found 0 interactions.", "WARN")
        else:
            for s in summary["sites"]:
                parts = ", ".join(f"{k}: {v}" for k, v in s["counts"].items() if v)
                self.log(f"Site {s['longname'] or s['hetid']}: {parts}", "OK")

        pse_path = run_dir / f"{runname}.pse"
        self._build_pse(complex_pdb, xml_path, pse_path)

        for pattern in ("plipfixed.*", "plipfixed*"):
            for junk in run_dir.glob(pattern):
                try: junk.unlink()
                except OSError: pass

        self._write_summary(run_dir, runname, complex_pdb, pse_path, summary)
        self.results = sorted(p for p in run_dir.iterdir() if p.is_file())
        self.progress(1.0)
        self.log(f"Done. {len(self.results)} files in {run_dir}", "OK")
        return run_dir

    def _build_pse(self, complex_pdb: Path, xml_path: Path, out_pse: Path) -> None:
        self.log("Building PyMOL session (.pse) from PLIP XML ...", "INFO")
        script = self.run_dir / "_build_pse.py"           # type: ignore[union-attr]
        script.write_text(PSE_SCRIPT, encoding="utf-8")

        cfg = self.run_dir / "_pse_cfg.json"              # type: ignore[union-attr]
        cfg.write_text(json.dumps({
            "complex": str(complex_pdb),
            "xml":     str(xml_path),
            "out":     str(out_pse),
            "keep_waters": not self.opts.remove_waters,
        }, ensure_ascii=False), encoding="utf-8")

        rc = 0
        try:
            rc = self._run([_python_exe(), str(script), str(cfg)])
        finally:
            # clean up temp files even if _run raised (e.g. cancelled)
            for f in (script, cfg):
                try: f.unlink()
                except OSError: pass

        if rc == 0 and out_pse.exists():
            size = out_pse.stat().st_size
            self.log(f"PyMOL session created: {out_pse.name} ({size:,} bytes)", "OK")
        else:
            raise RuntimeError(
                "Failed to build the PyMOL session (.pse).\n"
                "Check that 'pymol' is installed in this Python:\n"
                f"    {_python_exe()} -m pip install pymol-open-source\n"
                "The XML report and CSV tables were still produced.")

    def _write_summary(self, run_dir: Path, runname: str,
                       complex_pdb: Path, pse_path: Path,
                       summary: Optional[dict]) -> None:
        o = self.opts
        bar = "=" * 78
        lines = [
            bar,
            f"  {APP_NAME} v{VERSION} - Run Summary",
            bar,
            f"Date        : {human_time()}",
            f"Run name    : {runname}",
            f"Complex     : {complex_pdb.name}",
            f"Protein     : {o.protein or o.complex}",
            f"Ligand      : {o.ligand or '(inside complex file)'}",
            f"PyMOL scene : {pse_path.name}",
            f"Options     : threads={o.threads}  keepmod={o.keepmod}  "
            f"dnareceptor={o.dnareceptor}  addH={o.add_hydrogens}  "
            f"keep_waters={not o.remove_waters}",
            "-" * 78,
        ]
        total_inter = 0
        if summary:
            sites = summary["sites"]
            lines.append(f"Binding sites : {len(sites)}")
            lines.append("-" * 78)
            # accumulate a per-type total across all sites
            type_totals: dict = {}
            for s in sites:
                site_id = f"{s['hetid']}:{s['chain']}:{s['position']}"
                lines.append(f"[{site_id}] {s['longname'] or s['hetid']}")
                lines.append(f"  SMILES   : {s['smiles']}")
                if s.get("inchikey"):
                    lines.append(f"  InChIKey : {s['inchikey']}")
                counts = s["counts"]
                for k, v in counts.items():
                    type_totals[k] = type_totals.get(k, 0) + v
                    total_inter += v
                    if v:
                        lines.append(f"  {k:<16s}: {v}")
            lines.append("-" * 78)
            lines.append("Interaction totals (all sites):")
            if type_totals:
                for k in sorted(type_totals, key=lambda x: -type_totals[x]):
                    lines.append(f"  {k:<18s}: {type_totals[k]}")
            else:
                lines.append("  (none detected)")
            lines.append(f"  {'TOTAL':<18s}: {total_inter}")
        else:
            lines.append("No PLIP XML report was produced for this run.")
        lines.append("-" * 78)
        try:
            from plip.basic.config import __citation_information__ as cite  # type: ignore
            lines += ["Please cite PLIP:", str(cite)]
        except Exception:
            pass
        lines += ["-" * 78, "Files in this run:"]
        lines += [f"  {p.name}  ({p.stat().st_size:,} bytes)"
                  for p in sorted(run_dir.iterdir()) if p.is_file()]
        lines.append(bar)
        (run_dir / "run_summary.txt").write_text("\n".join(lines), encoding="utf-8")
        self.log(f"Summary written: run_summary.txt ({total_inter} interactions)", "OK")


# ---------------------------------------------------------------------------
#  GUI
# ---------------------------------------------------------------------------

try:
    import tkinter as tk
    from tkinter import ttk, filedialog, messagebox
    _HAS_TK = True
except Exception:
    _HAS_TK = False


if _HAS_TK:

    class App(tk.Tk):
        BG = "#f4f6fa"
        ACCENT = "#0e7c66"
        TEXT = "#1f2937"
        MUTED = "#6b7280"

        def __init__(self):
            super().__init__()
            self.title(f"{APP_NAME} {VERSION} - Protein-Ligand Interaction Analysis")
            self.geometry("920x780")
            self.minsize(800, 640)
            self.configure(bg=self.BG)

            # --- icon (window + taskbar) ---
            _apply_icon(self)

            self.log_queue: "queue.Queue[Tuple[str, str]]" = queue.Queue()
            self.cancel_evt = threading.Event()
            self.worker: Optional[threading.Thread] = None
            self.pipeline: Optional[Pipeline] = None
            self.last_run_dir: Optional[Path] = None

            self._style()
            self._layout()
            self.after(120, self._drain_log)
            # cancel any running analysis and stop subprocesses on close
            self.protocol("WM_DELETE_WINDOW", self._on_close)

        # ----------------------------------------------------------
        def _style(self):
            st = ttk.Style(self)
            st.theme_use("clam")
            st.configure(".", font=("Segoe UI", 10),
                         background=self.BG, foreground=self.TEXT)
            for w in ("TFrame", "TLabelframe", "TCheckbutton", "TRadiobutton",
                      "TLabel", "TEntry", "TButton", "TListbox"):
                st.configure(w, background=self.BG)
            st.configure("Title.TLabel", background=self.BG, foreground="#123a5c",
                         font=("Segoe UI", 16, "bold"))
            st.configure("Sub.TLabel", background=self.BG, foreground=self.MUTED,
                         font=("Segoe UI", 10))
            st.configure("Muted.TLabel", background=self.BG, foreground=self.MUTED)
            st.configure("Section.TLabel", background=self.BG,
                         foreground="#0e7c66", font=("Segoe UI", 10, "bold"))
            st.configure("TLabelframe.Label", background=self.BG,
                         foreground="#123a5c", font=("Segoe UI", 11, "bold"))
            st.configure("TLabelframe", background=self.BG, relief="flat",
                         bordercolor="#d0d7de")
            st.configure("TButton", font=("Segoe UI", 10), padding=6)
            st.configure("Browse.TButton", font=("Segoe UI", 9), padding=(8, 3))
            st.configure("Big.TButton", font=("Segoe UI", 12, "bold"),
                         background=self.ACCENT, foreground="white", padding=12)
            st.map("Big.TButton",
                   background=[("active", "#0a5c4c"), ("disabled", "#a9b8b3")],
                   foreground=[("disabled", "#eef2f0")])
            st.configure("Horizontal.TProgressbar", troughcolor="#e2e8f0",
                         background="#1f6feb", thickness=14)
            st.configure("Summary.TLabel", background="#eef4f2",
                         foreground="#1f2937", font=("Segoe UI", 9))
            st.configure("SummaryVal.TLabel", background="#eef4f2",
                         foreground="#0e7c66", font=("Segoe UI", 10, "bold"))

        # ----------------------------------------------------------
        def _add_tooltip(self, widget, text):
            """Attach a simple hover tooltip to *widget*."""
            def on_enter(_e):
                x = widget.winfo_rootx() + widget.winfo_width() // 2
                y = widget.winfo_rooty() + widget.winfo_height()
                self._tooltip = tk.Toplevel(self)
                self._tooltip.wm_overrideredirect(True)
                self._tooltip.wm_geometry(f"+{x - 60}+{y + 4}")
                tk.Label(self._tooltip, text=text, justify="left",
                         bg="#1f2937", fg="#e2e8f0", padx=6, pady=3,
                         font=("Segoe UI", 9)
                         ).pack()
            def on_leave(_e):
                if getattr(self, "_tooltip", None):
                    self._tooltip.destroy()
                    self._tooltip = None
            widget.bind("<Enter>", on_enter)
            widget.bind("<Leave>", on_leave)

        def _setup_dragdrop(self, entry):
            """Best-effort drag-and-drop for a file entry (X11); Browse buttons
            remain the universal fallback."""
            try:
                entry.bind("<DragEnter>", lambda _e: entry.configure(
                    insertbackground=self.ACCENT))
                entry.bind("<DragLeave>", lambda _e: entry.configure(
                    insertbackground="#1f2937"))
                entry.bind("<Drop>", lambda e: self._on_drop(entry, e.data))
            except Exception:
                pass

        def _on_drop(self, entry, data):
            paths = str(data).strip("{}").split()
            if paths and os.path.isfile(paths[0]):
                entry.delete(0, "end")
                entry.insert(0, paths[0])
                self._scan()

        # ----------------------------------------------------------
        def _layout(self):
            pad = {"padx": 14, "pady": 6}

            # ---- header ----
            ttk.Label(self, style="Title.TLabel",
                      text=f"{APP_NAME} - Protein-Ligand Interaction Analysis"
                      ).pack(anchor="w", padx=18, pady=(12, 2))
            ttk.Label(self, style="Sub.TLabel",
                      text="Pick files, click Analyze, and open the generated "
                           ".pse in PyMOL."
                      ).pack(anchor="w", padx=18, pady=(0, 8))

            # ---- main scrollable container ----
            canvas = tk.Canvas(self, highlightthickness=0, bg=self.BG)
            scrollbar = ttk.Scrollbar(self, orient="vertical",
                                      command=canvas.yview)
            canvas.configure(yscrollcommand=scrollbar.set)
            scrollbar.pack(side="right", fill="y")
            canvas.pack(side="left", fill="both", expand=True)
            inner = ttk.Frame(canvas)
            inner_id = canvas.create_window((0, 0), window=inner, anchor="nw")
            canvas.bind("<Configure>",
                        lambda _e: canvas.itemconfigure(inner_id, width=canvas.winfo_width()))
            inner.bind("<Configure>",
                       lambda _e: canvas.configure(
                           scrollregion=canvas.bbox("all")))
            inner.columnconfigure(1, weight=1)

            def add_section(parent, title):
                lf = ttk.LabelFrame(parent, text=f"  {title}  ")
                lf.pack(fill="x", **pad)
                lf.columnconfigure(1, weight=1)
                return lf

            # ============ Input section ============
            lf1 = add_section(inner, "Input")
            self.lf1 = lf1
            self.mode = tk.StringVar(value="two")
            ttk.Radiobutton(lf1, value="two", variable=self.mode,
                            text="Protein + ligand in two separate files",
                            command=self._mode_changed
                            ).grid(row=0, column=0, columnspan=3, sticky="w",
                                   padx=10, pady=(8, 2))
            ttk.Radiobutton(lf1, value="one", variable=self.mode,
                            text="One ready-made complex file (ligand is HETATM inside)",
                            command=self._mode_changed
                            ).grid(row=1, column=0, columnspan=3, sticky="w",
                                   padx=10, pady=(0, 6))

            self.lbl_p = ttk.Label(lf1, text="Protein:")
            self.ent_p = ttk.Entry(lf1)
            self.btn_p = ttk.Button(lf1, text="Browse...", style="Browse.TButton",
                                    command=lambda: self._pick(self.ent_p, PROTEIN_EXTS, "Protein"))
            self.lbl_l = ttk.Label(lf1, text="Ligand:")
            self.ent_l = ttk.Entry(lf1)
            self.btn_l = ttk.Button(lf1, text="Browse...", style="Browse.TButton",
                                    command=lambda: self._pick(self.ent_l, LIGAND_EXTS, "Ligand"))
            self.lbl_c = ttk.Label(lf1, text="Complex:")
            self.ent_c = ttk.Entry(lf1)
            self.btn_c = ttk.Button(lf1, text="Browse...", style="Browse.TButton",
                                    command=lambda: self._pick(self.ent_c, PROTEIN_EXTS, "Complex"))
            for e in (self.ent_p, self.ent_l, self.ent_c):
                e.bind("<FocusOut>", lambda _e: self._scan())
                self._setup_dragdrop(e)
                self._add_tooltip(e, "Drag a file here or click Browse...")

            self.scan_var = tk.StringVar(value="")
            ttk.Label(lf1, textvariable=self.scan_var, style="Muted.TLabel",
                      wraplength=760, justify="left"
                      ).grid(row=5, column=0, columnspan=3, sticky="w",
                             padx=12, pady=(2, 10))

            # ============ Output folder section ============
            lf2 = add_section(inner, "Output folder")
            self.lf2 = lf2
            ttk.Label(lf2, text="Folder:").grid(row=0, column=0, sticky="e",
                                                padx=(10, 6), pady=6)
            self.ent_out = ttk.Entry(lf2)
            self.ent_out.grid(row=0, column=1, sticky="we", padx=4, pady=6)
            ttk.Button(lf2, text="Browse...", style="Browse.TButton",
                       command=self._pick_out).grid(row=0, column=2, padx=(4, 10))
            self._setup_dragdrop(self.ent_out)
            ttk.Label(lf2, style="Muted.TLabel",
                      text="Each run creates its own sub-folder; nothing is overwritten."
                      ).grid(row=1, column=1, sticky="w", padx=4, pady=(0, 8))

            # ============ Options section ============
            self.adv = tk.BooleanVar(value=False)
            self.btn_adv = ttk.Checkbutton(inner, text="Advanced options",
                                           variable=self.adv, command=self._toggle_adv)
            self.btn_adv.pack(anchor="w", padx=20)
            self.lf_adv = ttk.LabelFrame(inner, text="  Advanced  ")
            self.opt_keep_water = tk.BooleanVar(value=False)
            self.opt_add_h    = tk.BooleanVar(value=True)
            cb1 = ttk.Checkbutton(self.lf_adv, variable=self.opt_keep_water,
                                  text="Keep waters (enables water-bridge detection)")
            cb1.grid(row=0, column=0, sticky="w", padx=16, pady=3)
            self._add_tooltip(cb1, "Keep crystal waters so PLIP can detect water bridges.")
            cb2 = ttk.Checkbutton(self.lf_adv, variable=self.opt_add_h,
                                  text="Add polar hydrogens to the ligand if missing")
            cb2.grid(row=0, column=1, sticky="w", padx=16, pady=3)
            self._add_tooltip(cb2, "Protonate the ligand before analysis (ligand only).")
            ttk.Label(self.lf_adv, style="Muted.TLabel",
                      text="Unchecked (default): strip waters and buffers. "
                           "Checked: keep crystal waters in the complex."
                      ).grid(row=1, column=0, columnspan=2, sticky="w",
                             padx=16, pady=(0, 6))

            # ============ Run section ============
            lf_run = add_section(inner, "Run")
            self.lf_run = lf_run
            self.btn_run = ttk.Button(lf_run, text="Analyze and save PyMOL session",
                                      style="Big.TButton", command=self._start)
            self.btn_run.pack(fill="x", padx=10, pady=(8, 4))
            self._add_tooltip(self.btn_run, "Run PLIP and build the PyMOL .pse session.")

            bar = ttk.Frame(lf_run)
            bar.pack(fill="x", padx=10, pady=(0, 4))
            self.pbar = ttk.Progressbar(bar, mode="determinate", maximum=100)
            self.pbar.pack(side="right", fill="x", expand=True)
            self.btn_cancel = ttk.Button(bar, text="Cancel", width=8,
                                         command=self._cancel, state="disabled")
            self.btn_cancel.pack(side="left", padx=(0, 8))

            self.status_var = tk.StringVar(value="Ready.")
            self.lbl_status = ttk.Label(lf_run, textvariable=self.status_var,
                                        wraplength=760, justify="left")
            self.lbl_status.pack(anchor="w", padx=10, pady=(2, 6))

            # ============ Results section ============
            lf3 = add_section(inner, "Results")
            self.lf3 = lf3
            # summary panel: interaction counts by type
            self.sum_frame = ttk.Frame(lf3)
            self.sum_frame.pack(fill="x", padx=10, pady=(8, 4))
            self.sum_labels = {}
            for i, (key, label) in enumerate([
                    ("hbond", "H-Bonds"), ("hydrophobic", "Hydrophobic"),
                    ("water", "Water Bridges"), ("salt", "Salt Bridges"),
                    ("pistack", "π-Stacking"), ("pication", "π-Cation"),
                    ("halogen", "Halogen"), ("metal", "Metal Complex")]):
                ttk.Label(self.sum_frame, text=f"{label}:", style="Summary.TLabel"
                         ).grid(row=0, column=i * 2, sticky="e", padx=(4, 0))
                var = tk.StringVar(value="0")
                ttk.Label(self.sum_frame, textvariable=var, style="SummaryVal.TLabel"
                         ).grid(row=0, column=i * 2 + 1, sticky="w", padx=(0, 8))
                self.sum_labels[key] = var
            self.sum_site_var = tk.StringVar(value="No run yet.")
            ttk.Label(self.sum_frame, textvariable=self.sum_site_var,
                      style="Muted.TLabel").grid(row=1, column=0, columnspan=16,
                                                 sticky="w", padx=4, pady=(4, 0))

            self.lst = tk.Listbox(lf3, font=("Consolas", 9),
                                  activestyle="none", height=6)
            self.lst.pack(fill="both", expand=True, padx=10, pady=(4, 4))
            bf = ttk.Frame(lf3)
            bf.pack(fill="x", padx=10, pady=(0, 10))
            ttk.Button(bf, text="Open .pse in PyMOL",
                       command=self._open_pymol).pack(side="left", padx=(0, 6))
            ttk.Button(bf, text="Open output folder",
                       command=self._open_folder).pack(side="left", padx=(0, 6))
            ttk.Button(bf, text="Open selected file",
                       command=self._open_selected).pack(side="left")

            # ============ Log section ============
            ttk.Label(inner, text="Log:", style="Muted.TLabel"
                     ).pack(anchor="w", padx=20, pady=(6, 0))
            self.txt = tk.Text(inner, height=8, wrap="none",
                               bg="#101418", fg="#d7e2ec",
                               insertbackground="#d7e2ec",
                               font=("Consolas", 9), state="disabled")
            sb = ttk.Scrollbar(inner, command=self.txt.yview)
            self.txt.configure(yscrollcommand=sb.set)
            sb.pack(side="right", fill="y", padx=(0, 14), pady=(0, 10))
            self.txt.pack(fill="both", expand=False, padx=(14, 0), pady=(0, 10))
            for tag, col in [("INFO", "#9fc3e8"), ("OK", "#7ee2a8"),
                             ("WARN", "#ffcc7a"), ("ERR", "#ff8f8f"),
                             ("CMD", "#8b98a5"), ("OUT", "#c6d3de")]:
                self.txt.tag_configure(tag, foreground=col)

            self._mode_changed()

        # ----------------------------------------------------------
        def _mode_changed(self):
            two = self.mode.get() == "two"
            for w in (self.lbl_p, self.ent_p, self.btn_p,
                      self.lbl_l, self.ent_l, self.btn_l,
                      self.lbl_c, self.ent_c, self.btn_c):
                w.grid_forget()
            if two:
                self.lbl_p.grid(row=2, column=0, sticky="e", padx=(10, 6), pady=4)
                self.ent_p.grid(row=2, column=1, sticky="we", padx=4, pady=4)
                self.btn_p.grid(row=2, column=2, padx=(4, 10))
                self.lbl_l.grid(row=3, column=0, sticky="e", padx=(10, 6), pady=4)
                self.ent_l.grid(row=3, column=1, sticky="we", padx=4, pady=4)
                self.btn_l.grid(row=3, column=2, padx=(4, 10))
            else:
                self.lbl_c.grid(row=2, column=0, sticky="e", padx=(10, 6), pady=4)
                self.ent_c.grid(row=2, column=1, sticky="we", padx=4, pady=4)
                self.btn_c.grid(row=2, column=2, padx=(4, 10))
            self._scan()

        def _toggle_adv(self):
            if self.adv.get():
                self.lf_adv.pack(fill="x", padx=14, pady=2, after=self.btn_adv)
            else:
                self.lf_adv.pack_forget()

        def _pick(self, entry, exts, title):
            ft = [(f"{title} files", " ".join("*" + e for e in exts)),
                  ("All files", "*.*")]
            p = filedialog.askopenfilename(title=f"Select {title} file", filetypes=ft)
            if p:
                entry.delete(0, "end")
                entry.insert(0, p)
                self._scan()
                if not self.ent_out.get().strip():
                    self.ent_out.insert(0, str(Path(p).parent / "PLIP_Results"))

        def _pick_out(self):
            p = filedialog.askdirectory(title="Select output folder")
            if p:
                self.ent_out.delete(0, "end")
                self.ent_out.insert(0, p)

        def _scan(self):
            try:
                p = (self.ent_c.get().strip() if self.mode.get() == "one"
                     else self.ent_l.get().strip() or self.ent_p.get().strip())
                if not p:
                    self.scan_var.set("")
                    return
                path = Path(p)
                if not path.exists():
                    self.scan_var.set("File does not exist.")
                    return
                ext = path.suffix.lower()
                if ext not in LIGAND_EXTS + PROTEIN_EXTS:
                    self.scan_var.set("")
                    return
                # non-PDB ligand formats cannot be parsed by the PDB scanner;
                # announce them as a ligand file instead of "no ligand found"
                if ext in (".sdf", ".mol2", ".mol", ".pdbqt"):
                    self.scan_var.set("Ligand file (" + ext + ") - will be converted on run.")
                    return
                # exclude waters, buffers and metal ions from ligand detection
                nonwater = WATER_CODES | COMMON_BUFFERS | METAL_IONS
                groups = [g for g in scan_het_groups(path)
                          if g.code.upper() not in nonwater]
                if groups:
                    txt = "Ligand detected: " + ", ".join(
                        f"{g.label} ({g.nheavy} heavy atoms)" for g in groups[:4])
                    if len(groups) > 4:
                        txt += f" and {len(groups)-4} more"
                    self.scan_var.set(txt)
                else:
                    atom_ligs = [c for c in detect_atom_ligands(path)
                                 if c not in nonwater]
                    if atom_ligs:
                        self.scan_var.set(
                            "Ligand stored as ATOM (" + ", ".join(atom_ligs) +
                            ") - will be rewritten as HETATM automatically.")
                    else:
                        self.scan_var.set("No ligand HETATM group found in this file.")
            except Exception:
                self.scan_var.set("")

        # ----------------------------------------------------------
        def _log(self, msg, level="INFO"):
            self.log_queue.put((msg, level))

        def _drain_log(self):
            try:
                while True:
                    msg, level = self.log_queue.get_nowait()
                    self.txt.configure(state="normal")
                    self.txt.insert("end", f"[{clock()}] {msg}\n", level)
                    self.txt.see("end")
                    self.txt.configure(state="disabled")
            except queue.Empty:
                pass
            self.after(120, self._drain_log)

        def _set_progress(self, frac): self.pbar["value"] = int(frac * 100)
        def _set_status(self, text):   self.status_var.set(text)

        # ----------------------------------------------------------
        def _gather(self) -> Options:
            def pn(s):
                s = s.strip()
                return Path(s) if s else None
            o = Options(
                protein=pn(self.ent_p.get()),
                ligand =pn(self.ent_l.get()),
                complex=pn(self.ent_c.get()),
                out_base=pn(self.ent_out.get()),
                remove_waters=not self.opt_keep_water.get(),
                add_hydrogens=self.opt_add_h.get(),
            )
            if self.mode.get() == "two":
                o.complex = None
            else:
                o.protein = o.ligand = None
            return o

        def _start(self):
            if self.worker and self.worker.is_alive():
                return
            opts = self._gather()
            if opts.out_base is None:
                messagebox.showwarning("Output folder",
                                       "Please choose an output folder.")
                return
            if opts.complex is None and (opts.protein is None or opts.ligand is None):
                messagebox.showwarning("Missing input",
                                       "In two-file mode both protein and ligand are required.")
                return
            missing = [str(p) for p in (opts.protein, opts.ligand, opts.complex)
                       if p and not p.exists()]
            if missing:
                messagebox.showerror("File not found",
                                     "These files do not exist:\n" + "\n".join(missing))
                return

            self.lst.delete(0, "end")
            self.txt.configure(state="normal")
            self.txt.delete("1.0", "end")
            self.txt.configure(state="disabled")
            self.cancel_evt.clear()
            # reset so Open buttons don't target a previous run if this one fails
            self.last_run_dir = None
            self.btn_run.configure(state="disabled")
            self.btn_cancel.configure(state="normal")
            self._set_progress(0)

            def work():
                t0 = time.time()
                runlog = RunLog(self._log)
                try:
                    pipe = Pipeline(opts, runlog,
                                    lambda s: self.after(0, self._set_status, s),
                                    lambda f: self.after(0, self._set_progress, f),
                                    self.cancel_evt)
                    self.pipeline = pipe
                    run_dir = pipe.run()
                    self.last_run_dir = run_dir
                    self.after(0, self._load_results, run_dir)
                    self.after(0, self._set_status,
                               f"Done in {time.time()-t0:.0f}s  ->  {run_dir}")
                    self.after(0, self._open_folder)
                except InterruptedError:
                    runlog("Cancelled.", "WARN")
                    self._capture_run_dir(pipe)
                    self.after(0, self._set_status, "Cancelled.")
                except Exception as e:
                    tb = traceback.format_exc()
                    msg = str(e)
                    runlog(f"Error: {msg}", "ERR")
                    runlog(tb, "ERR")
                    logpath = runlog.write_error(tb)
                    # preserve the run dir so the user can still open the
                    # partial output folder (XML/CSVs produced before the
                    # failure) even though the run did not complete
                    self._capture_run_dir(pipe)

                    def show(m=msg, lp=logpath):
                        self._set_status(f"Error: {m} | log: {lp}")
                        messagebox.showerror(
                            "Analysis failed",
                            f"{m}\n\nFull traceback saved to:\n{lp}")
                        self._os_open(lp)

                    self.after(0, show)
                finally:
                    runlog.close()
                    self.after(0, self._run_finished)

            self.worker = threading.Thread(target=work, daemon=True)
            self.worker.start()

        def _cancel(self):
            self.cancel_evt.set()
            proc = getattr(self.pipeline, "_proc", None) if self.pipeline else None
            if proc is not None and proc.poll() is None:
                try: proc.kill()
                except Exception: pass
            self._set_status("Cancelling ...")

        def _capture_run_dir(self, pipe):
            # record the run directory even when the run failed mid-way, so
            # the Open-results button can still target the partial output
            rd = getattr(pipe, "run_dir", None) if pipe is not None else None
            if rd is not None:
                self.last_run_dir = rd

        def _on_close(self):
            # if a run is in progress, cancel it (which kills the subprocess)
            # and wait for the worker thread to finish before destroying the
            # window, so no child process is orphaned and no late self.after()
            # callback fires against a destroyed interpreter
            if self.worker and self.worker.is_alive():
                self._cancel()
                self._wait_and_destroy()
            else:
                self.destroy()

        def _wait_and_destroy(self):
            if self.worker and self.worker.is_alive():
                # poll until the worker exits (it will, because _cancel killed
                # the subprocess and _run raises InterruptedError), then destroy
                self.after(100, self._wait_and_destroy)
            else:
                self.destroy()

        def _run_finished(self):
            self.btn_run.configure(state="normal")
            self.btn_cancel.configure(state="disabled")

        # ----------------------------------------------------------
        # map summary-panel keys to the interaction-type XML tags
        _SUMMARY_TAGS = {
            "hbond": "hydrogen_bonds",
            "hydrophobic": "hydrophobic_interactions",
            "water": "water_bridges",
            "salt": "salt_bridges",
            "pistack": "pi_stacks",
            "pication": "pi_cation_interactions",
            "halogen": "halogen_bonds",
            "metal": "metal_complexes",
        }

        def _count_interactions(self, xml_path: Path) -> dict:
            """Parse the PLIP XML and count interactions of each type."""
            counts = {k: 0 for k in self._SUMMARY_TAGS}
            try:
                from lxml.etree import parse
                root = parse(str(xml_path)).getroot()
            except Exception:
                return counts
            for bs in root.iter("bindingsite"):
                inter = bs.find("interactions")
                if inter is None:
                    continue
                for key, tag in self._SUMMARY_TAGS.items():
                    counts[key] += len(inter.findall(tag))
            return counts

        def _load_results(self, run_dir: Path):
            self.lst.delete(0, "end")
            for p in sorted(run_dir.iterdir()):
                if p.is_file():
                    self.lst.insert("end", f"{p.name}   ({p.stat().st_size:,} B)")
            # refresh the interaction-count summary panel
            xmls = sorted(run_dir.glob("*.xml"))
            counts = {}
            for x in xmls:
                counts = self._count_interactions(x)
                if any(counts.values()):
                    break
            for key, var in self.sum_labels.items():
                var.set(str(counts.get(key, 0)))
            total = sum(counts.values())
            self.sum_site_var.set(
                f"Binding sites: {len(xmls)}  |  "
                f"Total interactions: {total}  (run_dir: {run_dir.name})"
            )

        def _selected(self) -> Optional[Path]:
            sel = self.lst.curselection()
            if not sel or not self.last_run_dir:
                return None
            return self.last_run_dir / self.lst.get(sel[0]).split("   (")[0]

        def _first_pse(self) -> Optional[Path]:
            if not self.last_run_dir:
                return None
            pses = sorted(self.last_run_dir.glob("*.pse"))
            return pses[0] if pses else None

        def _open_folder(self):
            if self.last_run_dir:
                self._os_open(self.last_run_dir)

        def _open_selected(self):
            p = self._selected()
            if p: self._os_open(p)

        def _open_pymol(self):
            p = self._selected()
            if p is None or p.suffix.lower() != ".pse":
                p = self._first_pse()
            if p is None:
                messagebox.showinfo("PyMOL", "No .pse found in the last run.")
                return
            self._set_status(f"Opening {p.name} in PyMOL ...")
            try:
                flags = getattr(subprocess, "CREATE_NO_WINDOW", 0) if os.name == "nt" else 0
                subprocess.Popen([_python_exe(), "-m", "pymol", str(p)],
                                 creationflags=flags)
            except Exception as e:
                messagebox.showerror("PyMOL", str(e))

        @staticmethod
        def _os_open(path: Path):
            try:
                if sys.platform == "win32":
                    os.startfile(str(path))  # type: ignore
                elif sys.platform == "darwin":
                    subprocess.Popen(["open", str(path)])
                else:
                    subprocess.Popen(["xdg-open", str(path)])
            except Exception as e:
                messagebox.showerror("Open", str(e))


# ---------------------------------------------------------------------------
#  CLI
# ---------------------------------------------------------------------------

def run_headless(args) -> int:
    # avoid UnicodeEncodeError when stdout/stderr are redirected on Windows
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(errors="replace")
        except Exception:
            pass
    opts = Options(
        protein=Path(args.protein) if args.protein else None,
        ligand =Path(args.ligand)  if args.ligand  else None,
        complex=Path(args.complex) if args.complex else None,
        out_base=Path(args.out),
        runname=args.name or "",
        remove_waters=not args.keep_waters,
        add_hydrogens=not args.no_h,
        keepmod=args.keepmod,
        dnareceptor=args.dnareceptor,
        threads=args.threads,
    )

    def log(msg, level):
        print(f"[{level}] {msg}")

    runlog = RunLog(log)
    pipe = Pipeline(opts, runlog, lambda s: None, lambda f: None, threading.Event())
    try:
        pipe.run()
        return 0
    except Exception as e:
        tb = traceback.format_exc()
        log(f"Error: {e}", "ERR")
        lp = runlog.write_error(tb)
        log(f"Full traceback saved to: {lp}", "ERR")
        print(tb)
        return 1
    finally:
        runlog.close()


def _deps_missing() -> List[Tuple[str, str]]:
    mods = [("plip", "plip"), ("openbabel", "openbabel"),
            ("lxml", "lxml"), ("pymol", "pymol-open-source")]
    miss = []
    for mod, pip in mods:
        try:
            __import__(mod)
        except Exception:
            miss.append((mod, pip))
    return miss


def _run_quiet(cmd: List[str], timeout: int = 60):
    flags = getattr(subprocess, "CREATE_NO_WINDOW", 0) if os.name == "nt" else 0
    return subprocess.run(cmd, capture_output=True, text=True,
                          creationflags=flags, timeout=timeout)


def _interp_has_deps(py: str) -> bool:
    try:
        return _run_quiet([py, "-c",
                           "import plip, openbabel, lxml, pymol"]).returncode == 0
    except Exception:
        return False


def _candidate_interpreters() -> List[str]:
    cands: List[str] = []
    try:
        out = _run_quiet(["py", "-0p"], timeout=15).stdout or ""
        for line in out.splitlines():
            m = re.match(r"\s*-V:\S+\s*\*?\s*(.+)$", line)
            if m:
                cands.append(m.group(1).strip())
    except Exception:
        pass
    for exe in ("python", "pythonw"):
        try:
            out = _run_quiet(["where", exe], timeout=15).stdout or ""
            cands += [ln.strip() for ln in out.splitlines() if ln.strip()]
        except Exception:
            pass
    # non-Windows: best-effort look for other python interpreters on PATH
    if sys.platform != "win32":
        for exe in ("python3", "python"):
            q = shutil.which(exe)
            if q:
                cands.append(q)
    for base in (Path(os.environ.get("LOCALAPPDATA", "")) / "Programs" / "Python",
                 Path(os.environ.get("PROGRAMFILES", "")) / "Python"):
        try:
            if base.is_dir():
                for d in sorted(base.iterdir()):
                    for name in ("python.exe", "pythonw.exe"):
                        q = d / name
                        if q.exists():
                            cands.append(str(q))
        except Exception:
            pass
    seen, out = set(), []
    for c in cands:
        k = os.path.normcase(os.path.abspath(c))
        if k not in seen:
            seen.add(k)
            out.append(c)
    return out


def _find_ready_interpreter() -> Optional[str]:
    me = os.path.normcase(os.path.abspath(sys.executable))
    for cand in _candidate_interpreters():
        p = os.path.normcase(os.path.abspath(cand))
        if p == me:
            continue
        tester = cand
        if tester.lower().endswith("pythonw.exe"):
            twin = tester[:-len("w.exe")] + ".exe"
            tester = twin if os.path.exists(twin) else cand
        if _interp_has_deps(tester):
            if tester.lower().endswith("python.exe"):
                w = tester[:-len(".exe")] + "w.exe"
                if os.path.exists(w):
                    return w
            return tester
    return None


def _pip_install_gui(missing) -> bool:
    # make sure the taskbar icon is used before Tk creates any window
    _set_windows_appid()

    pkgs = [pip for _, pip in missing]
    root = tk.Tk(); root.withdraw()
    _apply_icon(root)                       # icon for the hidden root

    yes = messagebox.askyesno(
        "Install dependencies",
        "These packages are missing in the current Python:\n\n"
        + ", ".join(m for m, _ in missing)
        + "\n\nInstall them now with pip? (requires internet)")
    if not yes:
        root.destroy()
        return False

    win = tk.Toplevel(root)
    win.title("Installing packages ...")
    win.geometry("780x440")
    _apply_icon(win)                        # icon for the install window
    # block closing the progress window while pip is running (would TclError)
    win.protocol("WM_DELETE_WINDOW", lambda: None)

    txt = tk.Text(win, wrap="word", font=("Consolas", 9),
                  bg="#101418", fg="#d7e2ec")
    txt.pack(fill="both", expand=True, padx=8, pady=8)
    lbl = tk.Label(win, text="Please wait - do not close this window.",
                   bg="#f4f6fa", fg="#1f2937",
                   font=("Segoe UI", 10, "bold"))
    lbl.pack(side="bottom", fill="x", padx=8, pady=(0, 8))
    win.update()

    flags = getattr(subprocess, "CREATE_NO_WINDOW", 0) if os.name == "nt" else 0
    proc = subprocess.Popen([_python_exe(), "-m", "pip", "install", *pkgs],
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            text=True, encoding="utf-8", errors="replace",
                            creationflags=flags)
    assert proc.stdout is not None
    for line in proc.stdout:
        txt.insert("end", line); txt.see("end"); win.update()
    rc = proc.wait()
    lbl.configure(text="Install finished." if rc == 0 else "Install failed.")
    win.update()
    messagebox.showinfo("pip", "Install finished." if rc == 0 else "Install failed.")
    root.destroy()
    return rc == 0


def main(argv=None):
    ap = argparse.ArgumentParser(prog="plip_studio", description=APP_NAME)
    ap.add_argument("--headless", action="store_true")
    ap.add_argument("--protein"); ap.add_argument("--ligand"); ap.add_argument("--complex")
    ap.add_argument("--out", default="./PLIP_Results")
    ap.add_argument("--name", default="")
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--keepmod", action="store_true")
    ap.add_argument("--dnareceptor", action="store_true")
    ap.add_argument("--no-h", action="store_true")
    ap.add_argument("--keep-waters", action="store_true")
    args = ap.parse_args(argv)

    # --complex is mutually exclusive with --protein/--ligand
    if args.complex and (args.protein or args.ligand):
        ap.error("--complex cannot be combined with --protein/--ligand")
    # input flags only make sense in headless mode
    if (args.protein or args.ligand or args.complex) and not args.headless:
        ap.error("input flags (--protein/--ligand/--complex) require --headless")

    # bootstrap: re-exec in another interpreter that has the packages
    if os.environ.get("PLIPSTUDIO_REEXEC") != "1" and _deps_missing():
        good = _find_ready_interpreter()
        if good:
            print(f"Dependencies found in another interpreter: {good}")
            env = dict(os.environ)
            env["PLIPSTUDIO_REEXEC"] = "1"
            child = [good, os.path.abspath(__file__), *sys.argv[1:]]
            if args.headless:
                # headless: use python.exe (not pythonw.exe) and no
                # CREATE_NO_WINDOW so the child's stdout/stderr are captured
                # and its exit status propagated (pythonw discards all output)
                if os.name == "nt" and good.lower().endswith("pythonw.exe"):
                    py = good[:-len("w.exe")] + ".exe"
                    if os.path.exists(py):
                        child[0] = py
                        good = py
                # wait for the child and propagate its exit status; Popen+return
                # 0 would discard the result in headless mode
                return subprocess.call(child, env=env, creationflags=0)
            flags = getattr(subprocess, "CREATE_NO_WINDOW", 0) if os.name == "nt" else 0
            subprocess.Popen(child, env=env, creationflags=flags)
            return 0

    missing = _deps_missing()
    if args.headless:
        if missing:
            print("Missing packages: " + ", ".join(m for m, _ in missing))
            print("Install with:  python -m pip install " +
                  " ".join(p for _, p in missing))
            return 1
        return run_headless(args)

    if missing:
        if not _HAS_TK:
            print("Missing packages: " + ", ".join(m for m, _ in missing))
            return 1
        if not _pip_install_gui(missing):
            return 1

    if not _HAS_TK:
        print("Tkinter is not available in this Python; use --headless.")
        return 1

    # set the taskbar AppUserModelID *before* the first Tk window exists
    _set_windows_appid()

    app = App()
    app.mainloop()
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception:
        crash = Path(__file__).resolve().parent / CRASH_LOG
        tb = traceback.format_exc()
        try:
            with open(crash, "a", encoding="utf-8") as fh:
                fh.write(f"\n===== {human_time()} =====\n{tb}")
        except Exception:
            pass
        print(tb)
        if _HAS_TK:
            try:
                _set_windows_appid()
                r = tk.Tk(); r.withdraw()
                _apply_icon(r)
                messagebox.showerror("Unexpected error",
                                     f"See: {crash}")
                r.destroy()
            except Exception:
                pass
        try:
            if sys.platform == "win32":
                os.startfile(str(crash))  # type: ignore
            elif sys.platform == "darwin":
                subprocess.Popen(["open", str(crash)])
            else:
                subprocess.Popen(["xdg-open", str(crash)])
        except Exception:
            pass
        sys.exit(1)