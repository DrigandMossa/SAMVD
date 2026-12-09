"""Window state -> Config, with no tkinter dependency.

Deliberately separate from app.py.  app.py imports tkinter at module scope, so on a machine
without tkinter the whole module is unimportable and nothing in it can be tested - and the
window is the default entry point, reached by running samvd with no arguments.  Keeping the
mapping here means the part that can be wrong is testable everywhere, and can be checked for
agreement with the command-line path.

That agreement is the point.  Three entry points reading the same catalogue is how one of
them quietly stops honouring a rule the other two enforce.
"""

from typing import Any, Dict

from ..cli.args import default_detarget
from ..model import Config, Profile
from ..patient.parse import read_arg, read_bins, read_classifications
from ..patient.profile import normalise_allele

#: Every field the window collects, with the value it starts at.  Keys match Config where
#: the names line up; the file fields are paths, resolved by build_config.
GUI_DEFAULTS: Dict[str, Any] = {
    "program": "tolerance",
    "payload": "HMGCR-CD-dead",
    "capsid": "AAV8",
    "promoter": "ApoE-hAAT",
    "detarget": "",                # blank means the arm's default; "none" means none
    "marker": "none",
    "hinge": "CD8a hinge/TM",
    "costim": "4-1BB",
    "sc": False,
    "patient": "",
    "reference": "",
    "classify": "",
    "bins": "",
    # profile fields
    "antibody": "unknown",
    "titer": "",
    "ck": "",
    "hla_drb1": "",
    "statin": "unknown",
    "biopsy_c5b9": "not-done",
    "aav_nab": "",
    "epitope_domain": "unmapped",
}

#: Command-line options the window does not expose.  Listed rather than left implicit so a
#: reader knows what the window cannot do, and so the parity test can assert that the gap is
#: exactly this and has not silently grown.
NOT_IN_WINDOW = ("polya", "kozak", "name", "overrides", "catalytic_start", "regimen",
                 "route", "titer unit", "profile notes")


def _number(label: str, raw: str):
    raw = (raw or "").strip()
    if not raw:
        return None
    try:
        return float(raw.replace(",", "").split()[0])
    except (ValueError, IndexError):
        raise ValueError("%s needs a number, got %r." % (label, raw))


def build_config(values: Dict[str, Any]) -> Config:
    """Turn collected window values into a Config.

    Unknown keys are rejected rather than ignored: a typo in a field name would otherwise
    fall back to a default, which is how a window quietly stops honouring one of its own
    controls - and here several of those controls are the gate's inputs.
    """
    unknown = sorted(set(values) - set(GUI_DEFAULTS))
    if unknown:
        raise ValueError("Unknown window field(s): %s" % ", ".join(unknown))

    v = dict(GUI_DEFAULTS)
    v.update(values)

    raw_detarget = str(v["detarget"]).strip()
    if raw_detarget.lower() in ("none", "off"):
        detarget = []
    elif not raw_detarget:
        detarget = default_detarget(v["program"])
    else:
        detarget = [x.strip() for x in raw_detarget.split(",") if x.strip()]

    profile = Profile(
        antibody=v["antibody"],
        titer=_number("Titre", v["titer"]),
        ck=_number("Creatine kinase", v["ck"]),
        hla_drb1=[normalise_allele(a) for a in str(v["hla_drb1"]).replace(";", ",").split(",")
                  if a.strip()],
        statin=v["statin"],
        biopsy_c5b9=v["biopsy_c5b9"],
        aav_nab=_number("Anti-AAV titre", v["aav_nab"]),
        epitope_domain=v["epitope_domain"])

    return Config(
        program=v["program"], payload=v["payload"], capsid=v["capsid"],
        promoter=v["promoter"], detarget=detarget, marker=v["marker"],
        hinge=v["hinge"], costim=v["costim"], sc=bool(v["sc"]),
        patient_seq=read_arg(v["patient"]), reference_seq=read_arg(v["reference"]),
        profile=profile,
        classifications=read_classifications(v["classify"]), bins=read_bins(v["bins"]))
