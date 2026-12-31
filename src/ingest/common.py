"""Shared paths and logging for Phase 1 ingestion scripts."""

from __future__ import annotations

import logging
import os
import re
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
RAW = REPO_ROOT / "data" / "raw"
PROCESSED = REPO_ROOT / "data" / "processed"
LOGS = REPO_ROOT / "logs"


def get_logger(name: str) -> logging.Logger:
    """Module logger. Importing a module must not touch its log file, so handlers are
    attached only by start_logging(), called from the script's __main__ block."""
    logger = logging.getLogger(name)
    logger.setLevel(logging.INFO)
    return logger


def start_logging(logger: logging.Logger) -> None:
    """Log to stdout and to logs/<name>.log (overwritten on each run of the script). Under a graph configuration
    other than "full" (environment variable KG_CONFIGURATION, src/kg/common.py) the file is
    logs/<name>_<configuration>.log, so runs of the two configurations keep separate logs."""
    LOGS.mkdir(exist_ok=True)
    logger.handlers.clear()
    fmt = logging.Formatter("%(asctime)s %(levelname)s %(message)s")
    conf = os.environ.get("KG_CONFIGURATION", "full")
    name = logger.name if conf == "full" else f"{logger.name}_{conf}"
    for h in (logging.StreamHandler(sys.stdout),
              logging.FileHandler(LOGS / f"{name}.log", mode="w", encoding="utf-8")):
        h.setFormatter(fmt)
        logger.addHandler(h)


_WS = re.compile(r"\s+")


def norm_name(s: str) -> str:
    """Normalise a drug name for lookup: lowercase, trim, collapse whitespace."""
    return _WS.sub(" ", str(s).strip().lower())


# Trailing salt, counter-ion, ion and hydrate words removed by strip_salt(). Used only as a
# single retry when a name has no exact match; any hit found this way is marked "_stripped".
SALT_SUFFIXES = frozenset("""
    hydrochloride dihydrochloride hcl hydrobromide hbr hydroiodide
    sodium disodium trisodium potassium dipotassium calcium magnesium lithium zinc ammonium
    sulfate sulphate bisulfate hydrogensulfate mesylate mesilate dimesylate besylate besilate
    tosylate tosilate maleate dimaleate fumarate hemifumarate tartrate bitartrate citrate
    acetate diacetate succinate phosphate diphosphate nitrate bromide chloride iodide
    lactate gluconate malate napsylate pamoate embonate hyclate stearate edisylate
    ion cation anion salt
    hydrate monohydrate dihydrate trihydrate tetrahydrate pentahydrate hemihydrate
    sesquihydrate anhydrous
""".split())


# Chemical element names (IUPAC, plus common alternative spellings). A truncated SIDER name
# that is an element ("sodium", "lithium") stands for many different salts, so the
# sider_name_exact route never accepts one.
ELEMENTS = frozenset("""
    hydrogen helium lithium beryllium boron carbon nitrogen oxygen fluorine neon sodium magnesium
    aluminum aluminium silicon phosphorus sulfur sulphur chlorine argon potassium calcium scandium
    titanium vanadium chromium manganese iron cobalt nickel copper zinc gallium germanium arsenic
    selenium bromine krypton rubidium strontium yttrium zirconium niobium molybdenum technetium
    ruthenium rhodium palladium silver cadmium indium tin antimony tellurium iodine xenon cesium
    caesium barium lanthanum cerium praseodymium neodymium promethium samarium europium gadolinium
    terbium dysprosium holmium erbium thulium ytterbium lutetium hafnium tantalum tungsten rhenium
    osmium iridium platinum gold mercury thallium lead bismuth polonium astatine radon francium
    radium actinium thorium protactinium uranium neptunium plutonium americium curium berkelium
    californium einsteinium fermium mendelevium nobelium lawrencium rutherfordium dubnium
    seaborgium bohrium hassium meitnerium darmstadtium roentgenium copernicium nihonium flerovium
    moscovium livermorium tennessine oganesson
""".split())


def strip_salt(name: str) -> str:
    """Normalised name with trailing SALT_SUFFIXES words removed; always keeps the first word.
    e.g. "Cytarabine Hydrochloride" -> "cytarabine", "thiamine ion" -> "thiamine"."""
    words = norm_name(name).split(" ")
    while len(words) > 1 and words[-1].strip(",.;") in SALT_SUFFIXES:
        words.pop()
    return " ".join(words)
