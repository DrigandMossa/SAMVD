"""Mode dispatch and the process entry point."""

import os
import sys
from dataclasses import replace
from typing import List, Optional

from ..design.builder import build_design, resolve_parts
from ..export.files import write_outputs
from ..export.gatereport import to_gate_report
from ..gui import launch_gui
from ..model import Config, Design
from ..parts.payloads import PAYLOADS
from ..parts.programs import PROGRAMS, REGIMENS
from ..patient.gate import run_gate
from ..variants import gene_report, run_comparison, write_gene_files
from ..variants.program import CLOSING, genes as vcf_genes
from .args import build_parser, config_from_args, default_detarget, print_catalog
from .example import write_example
from .wizard import wizard


def report(d: Design, paths: List[str]) -> None:
    print("\n%s  |  %s bp  |  %s arm  |  payload %s  |  %s"
          % (d.name, format(d.total, ","), d.program, d.payload, d.backbone))
    if d.gate:
        print("gate: %s   allele: %s (%s rule)%s"
              % ("cleared" if d.gate.cleared else "NOT CLEARED", d.gate.allele, d.gate.rule,
                 ("   bin %s" % d.gate.bin_id) if d.gate.bin_id else ""))
    print("-" * 74)
    for f in d.features:
        print("%-10s %5d..%-6d %6d bp  %s" % (f.id, f.start, f.end, f.length, f.name))
    print("\nDesign checks")
    for level, text in d.messages:
        print("  [%s] %s" % (level, text))
    if paths:
        print("\nFiles written:")
        for p in paths:
            print("  " + p)


def _build_one(cfg: Config, program: str, payload: str, out: str, catalytic_start: int,
               gate_only: bool, detarget_explicit: bool) -> Design:
    if program not in PROGRAMS:
        raise ValueError("Unknown program %r. Choose from: %s" % (program, ", ".join(PROGRAMS)))
    payload = payload or PROGRAMS[program]["default"]
    cfg = replace(cfg, program=program, payload=payload)
    if not detarget_explicit:
        # Each arm's default detargeting does the opposite job to the others', so a regimen
        # that crosses arms must not carry the first arm's default into the second: miR-122
        # on a tolerance cassette suppresses the only compartment that arm works in.
        cfg = replace(cfg, detarget=default_detarget(program))
    if gate_only:
        # Validate the catalogue choices even though no cassette is laid out, so --gate
        # rejects anything the build would reject.
        resolve_parts(cfg)
        gate = run_gate(cfg, payload, catalytic_start)
        design = Design(cfg.name or payload, program, payload, cfg.capsid or PROGRAMS[program]["capsid"],
                        PAYLOADS[payload]["vector"], [], "", list(gate.findings), gate)
        print(to_gate_report(design, catalytic_start))
        return design
    design = build_design(cfg, catalytic_start)
    paths = write_outputs(design, out, catalytic_start)
    report(design, paths)
    return design


def main(argv: Optional[List[str]] = None) -> int:
    parser = build_parser()
    no_arguments = argv is None and len(sys.argv) == 1
    args = parser.parse_args(argv)

    if args.list:
        print_catalog()
        return 0
    if args.friendly:
        from ..friendly import run as friendly_run
        return friendly_run(auto=args.auto, outdir=args.out if args.out != "." else "samvd_design")
    if args.example:
        try:
            paths = write_example(args.example)
        except OSError as exc:
            print("Error: %s" % exc, file=sys.stderr)
            return 2
        print("Wrote an example patient set to %s:" % args.example)
        for p in paths:
            print("  " + p)
        print("\nStart with %s" % os.path.join(args.example, "README.txt"))
        return 0

    if args.vcf:
        try:
            wanted = vcf_genes()
            comp = run_comparison(args.vcf, wanted, args.normal_vcf, args.normal_sample, args.affected_sample,
                                  args.vcf_filtered, args.min_depth)
            stem = comp.tumor or os.path.splitext(os.path.basename(args.vcf))[0]
            files = write_gene_files(comp, wanted, args.out, stem, CLOSING, classify=True)
        except (ValueError, OSError) as exc:
            print("Error: %s" % exc, file=sys.stderr)
            return 2
        print(gene_report(comp, wanted, CLOSING))
        print("Files written:\n  " + "\n  ".join(files))
        return 0
    if args.normal_vcf:
        print("Error: --normal-vcf needs --vcf FILE.", file=sys.stderr)
        return 2

    wizard_mode = args.wizard
    if not wizard_mode and not args.gate and (args.gui or no_arguments):
        status = launch_gui()
        if status == 0 or args.gui:
            return status
        print("Falling back to text prompts.\n", file=sys.stderr)
        wizard_mode = True

    try:
        if wizard_mode:
            cfg, out = wizard()
            detarget_explicit = True
        else:
            cfg, out = config_from_args(args), args.out
            detarget_explicit = bool(args.detarget.strip())

        designs: List[Design] = []
        if args.regimen:
            if args.regimen not in REGIMENS:
                raise ValueError("Unknown regimen %r. Choose from: %s"
                                 % (args.regimen, ", ".join(REGIMENS)))
            R = REGIMENS[args.regimen]
            print("Regimen: %s\n%s\n" % (R["name"], R["tip"]))
            if args.capsid or args.promoter:
                # A regimen can cross backbones, where one capsid cannot serve both vectors
                # and resolve_parts would reject it. Each arm takes its own default, and the
                # user is told rather than left to wonder why their flag had no effect.
                print("Note: --capsid/--promoter are ignored for a regimen; each arm takes its "
                      "own default, since the arms can use different backbones. Build the "
                      "vectors separately to set them.\n")
            for payload in R["payloads"]:
                arm = PAYLOADS[payload]["arm"]
                print("\n=== %s (%s arm) ===" % (payload, arm))
                sub = replace(cfg, name="", capsid="", promoter=None)
                designs.append(_build_one(sub, arm, payload, out, args.catalytic_start,
                                          args.gate, detarget_explicit))
        else:
            designs.append(_build_one(cfg, cfg.program, cfg.payload, out, args.catalytic_start,
                                      args.gate, detarget_explicit))
    except (ValueError, OSError) as exc:
        print("Error: %s" % exc, file=sys.stderr)
        return 2
    except (KeyboardInterrupt, EOFError):
        print("\nCancelled.", file=sys.stderr)
        return 130

    if args.strict and any(level == "error" for d in designs for level, _ in d.messages):
        return 1
    return 0
