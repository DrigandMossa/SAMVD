"""Human-readable text summary of a design."""

from ..model import Design
from ..parts.programs import PROGRAMS


def to_summary(d: Design) -> str:
    lines = [d.name, "=" * len(d.name),
             "Arm: %s" % PROGRAMS[d.program]["name"],
             "Payload: %s    %s: %s    Backbone: %s    Size: %s bp"
             % (d.payload, "Envelope" if d.backbone == "lenti" else "Capsid", d.capsid,
                d.backbone, format(d.total, ",")),
             ""]
    if d.gate:
        lines += ["Gate: %s    Allele delivered: %s (%s rule)%s"
                  % ("cleared" if d.gate.cleared else "NOT CLEARED", d.gate.allele, d.gate.rule,
                     ("    bin %s" % d.gate.bin_id) if d.gate.bin_id else "")]
        if not d.gate.cleared:
            lines += ["", "This design was not cleared for this patient. It is laid out so the",
                      "reasons can be read in the gate report, not to be taken forward."]
        lines += [""]
    lines += ["%-10s %-14s %7s  %s" % ("id", "position", "bp", "element")]
    for f in d.features:
        # Only an explicit --override earns this note. Inferring it from "the sequence has
        # no N" would label a reference-derived insert as the user's own, in a report whose
        # job is recording whose sequence went in. The feature name already carries the
        # provenance exactly, so there is nothing to infer.
        note = "  (your sequence)" if f.custom else ""
        lines.append("%-10s %-14s %7d  %s%s"
                     % (f.id, "%d..%d" % (f.start, f.end), f.length, f.name, note))
    lines += ["", "Design checks"] + ["  [%s] %s" % (lv, tx) for lv, tx in d.messages]
    if d.basis:
        lines += ["", "Design basis", d.basis]
    lines += ["",
              "Elements written as N have a typical length only. Supply verified sequences with",
              "--override ID=SEQUENCE (ids are in the first column), --patient and --reference for",
              "an antigen payload, or --override goi=FILE for a synthetic construct.",
              "",
              "Research design tool. Producing virus requires institutional biosafety approval; a",
              "clinical product requires GMP manufacturing, preclinical safety data and regulatory",
              "authorization. Nothing here is a clinical protocol or a treatment recommendation."]
    return "\n".join(lines) + "\n"
