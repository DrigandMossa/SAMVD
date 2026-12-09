"""Tkinter designer window: pick an arm and a payload, enter the profile, run the gate."""

import os
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

from ..design.builder import build_design
from ..export.files import write_outputs
from ..export.gatereport import to_gate_report
from ..model import Config
from ..parts.elements import (COSTIM, DETARGET, HINGES, MARKERS, PROMOTERS,
                              capsids_for_backbone)
from ..parts.immunology import ANTIBODIES, COMPLEMENT_EVIDENCE
from ..parts.payloads import PAYLOADS
from ..parts.programs import PROGRAMS
from ..patient.profile import EPITOPE_VALUES, STATIN_VALUES
from ..version import __version__
from .state import build_config


class App:
    def __init__(self) -> None:
        self.root = tk.Tk()
        self.root.title("samvd %s - statin-associated autoimmune myopathy vector designer"
                        % __version__)
        self._build()

    # ---- layout -------------------------------------------------------
    def _build(self) -> None:
        pad = dict(padx=8, pady=3, sticky="w")
        frm = ttk.Frame(self.root, padding=12)
        frm.grid(row=0, column=0, sticky="nsew")
        self.root.columnconfigure(0, weight=1)
        self.root.rowconfigure(0, weight=1)
        frm.columnconfigure(1, weight=1)

        r = 0
        ttk.Label(frm, text="Design", font=("TkDefaultFont", 11, "bold")).grid(row=r, column=0, **pad)
        r += 1
        self.program = self._combo(frm, r, "Arm", list(PROGRAMS), "tolerance", self._on_program)
        r += 1
        self.payload, self.payload_box = self._combo(
            frm, r, "Payload", PROGRAMS["tolerance"]["payloads"], "HMGCR-CD-dead",
            self._on_payload, want_widget=True)
        r += 1
        self.note = ttk.Label(frm, text="", wraplength=660, foreground="#555")
        self.note.grid(row=r, column=0, columnspan=3, padx=8, pady=(0, 8), sticky="w")
        r += 1

        ttk.Label(frm, text="Patient profile",
                  font=("TkDefaultFont", 11, "bold")).grid(row=r, column=0, **pad)
        r += 1
        self.antibody = self._combo(frm, r, "Autoantibody", list(ANTIBODIES), "unknown")
        r += 1
        self.titer = self._entry(frm, r, "Anti-HMGCR titre")
        r += 1
        self.ck = self._entry(frm, r, "Creatine kinase, U/L")
        r += 1
        self.hla = self._entry(frm, r, "HLA-DRB1 (e.g. 11:01,03:01)")
        r += 1
        self.statin = self._combo(frm, r, "Statin", list(STATIN_VALUES), "unknown")
        r += 1
        self.c5b9 = self._combo(frm, r, "Sarcolemmal C5b-9", list(COMPLEMENT_EVIDENCE), "not-done")
        r += 1
        self.nab = self._entry(frm, r, "Anti-AAV titre (1:x)")
        r += 1
        self.epitope = self._combo(frm, r, "Epitope mapping", list(EPITOPE_VALUES), "unmapped")
        r += 1

        ttk.Label(frm, text="Patient sequence",
                  font=("TkDefaultFont", 11, "bold")).grid(row=r, column=0, **pad)
        r += 1
        self.patient = self._file(frm, r, "Patient CDS")
        r += 1
        self.reference = self._file(frm, r, "Reference CDS")
        r += 1
        self.classify = self._file(frm, r, "Classification TSV")
        r += 1
        self.bins = self._file(frm, r, "Haplotype bin TSV")
        r += 1

        ttk.Label(frm, text="Cassette", font=("TkDefaultFont", 11, "bold")).grid(row=r, column=0, **pad)
        r += 1
        self.capsid, self.capsid_box = self._combo(
            frm, r, "Capsid or envelope", capsids_for_backbone("aav"), "AAV8", want_widget=True)
        r += 1
        self.promoter = self._combo(frm, r, "Promoter", list(PROMOTERS), "ApoE-hAAT")
        r += 1
        self.detarget = self._combo(frm, r, "Detargeting", ["", "none"] + list(DETARGET), "")
        r += 1
        self.marker = self._combo(frm, r, "Marker (deletion arm)", list(MARKERS), "none")
        r += 1
        self.hinge = self._combo(frm, r, "Hinge (deletion arm)", list(HINGES), "CD8a hinge/TM")
        r += 1
        self.costim = self._combo(frm, r, "Costimulation (deletion arm)", list(COSTIM), "4-1BB")
        r += 1
        self.sc = tk.BooleanVar(value=False)
        ttk.Checkbutton(frm, text="self-complementary AAV", variable=self.sc).grid(row=r, column=1, **pad)
        r += 1
        self.out = self._file(frm, r, "Output folder", directory=True, default=".")
        r += 1

        bar = ttk.Frame(frm)
        bar.grid(row=r, column=0, columnspan=3, padx=8, pady=8, sticky="w")
        ttk.Button(bar, text="Run gate only", command=self._run_gate).grid(row=0, column=0, padx=(0, 8))
        ttk.Button(bar, text="Build vector", command=self._build_vector).grid(row=0, column=1)
        r += 1

        self.log = tk.Text(frm, height=18, width=100, wrap="word")
        self.log.grid(row=r, column=0, columnspan=3, padx=8, pady=4, sticky="nsew")
        frm.rowconfigure(r, weight=1)
        scroll = ttk.Scrollbar(frm, command=self.log.yview)
        scroll.grid(row=r, column=3, sticky="ns")
        self.log.configure(yscrollcommand=scroll.set)
        self._on_payload()

    def _combo(self, frm, row, label, values, default, command=None, want_widget=False):
        ttk.Label(frm, text=label).grid(row=row, column=0, padx=8, pady=3, sticky="w")
        var = tk.StringVar(value=default)
        box = ttk.Combobox(frm, textvariable=var, values=list(values), state="readonly", width=28)
        box.grid(row=row, column=1, padx=8, pady=3, sticky="w")
        if command:
            box.bind("<<ComboboxSelected>>", lambda _e: command())
        return (var, box) if want_widget else var

    def _entry(self, frm, row, label, default=""):
        ttk.Label(frm, text=label).grid(row=row, column=0, padx=8, pady=3, sticky="w")
        var = tk.StringVar(value=default)
        ttk.Entry(frm, textvariable=var, width=30).grid(row=row, column=1, padx=8, pady=3, sticky="w")
        return var

    def _file(self, frm, row, label, directory=False, default=""):
        ttk.Label(frm, text=label).grid(row=row, column=0, padx=8, pady=3, sticky="w")
        var = tk.StringVar(value=default)
        ttk.Entry(frm, textvariable=var, width=52).grid(row=row, column=1, padx=8, pady=3, sticky="we")

        def browse():
            path = filedialog.askdirectory() if directory else filedialog.askopenfilename()
            if path:
                var.set(path)
        ttk.Button(frm, text="Browse", command=browse).grid(row=row, column=2, padx=8, pady=3)
        return var

    # ---- events -------------------------------------------------------
    def _on_program(self) -> None:
        P = PROGRAMS[self.program.get()]
        self.payload_box.configure(values=P["payloads"])
        self.payload.set(P["default"])
        self.promoter.set(P["promoter"])
        # The arms do not share a backbone, so the capsid list changes with the arm rather
        # than offering choices the designer would then reject.
        self.capsid_box.configure(values=capsids_for_backbone(P["vector"]))
        self.capsid.set(P["capsid"])
        self.detarget.set("")
        self._on_payload()

    def _on_payload(self) -> None:
        key = self.payload.get()
        if key not in PAYLOADS:
            return
        p = PAYLOADS[key]
        bits = ["%s | %s arm | %s | %s rule | %s bp"
                % (p["gene"], p["arm"], p["vector"], p["allele_rule"], format(p["cds"], ","))]
        if p.get("epitope"):
            bits.append("Window: residues %d-%d of HMGCR (%s)"
                        % (p["epitope"][0], p["epitope"][1], p.get("epitope_name", "")))
        if p.get("restriction"):
            bits.append("Peptides selected for: %s - HLA-DRB1 type required"
                        % ", ".join(p["restriction"]))
        if p["allele_rule"] == "identity":
            bits.append("Antigen payload: the patient's own allele is preferred.")
        elif p["allele_rule"] == "function":
            bits.append("Functional payload: the patient's allele needs a benign classification.")
        self.note.configure(text="\n".join(bits) + "\n" + p["note"])

    # ---- actions ------------------------------------------------------
    def _values(self) -> dict:
        """Collect the widgets into plain values.  No logic here on purpose."""
        return {"program": self.program.get(), "payload": self.payload.get(),
                "capsid": self.capsid.get(), "promoter": self.promoter.get(),
                "detarget": self.detarget.get(), "marker": self.marker.get(),
                "hinge": self.hinge.get(), "costim": self.costim.get(),
                "sc": self.sc.get(),
                "patient": self.patient.get(), "reference": self.reference.get(),
                "classify": self.classify.get(), "bins": self.bins.get(),
                "antibody": self.antibody.get(), "titer": self.titer.get(),
                "ck": self.ck.get(), "hla_drb1": self.hla.get(),
                "statin": self.statin.get(), "biopsy_c5b9": self.c5b9.get(),
                "aav_nab": self.nab.get(), "epitope_domain": self.epitope.get()}

    def _config(self) -> Config:
        return build_config(self._values())

    def _write(self, text: str) -> None:
        self.log.delete("1.0", "end")
        self.log.insert("1.0", text)

    def _run_gate(self) -> None:
        try:
            design = build_design(self._config())
            self._write(to_gate_report(design))
        except (ValueError, OSError) as exc:
            messagebox.showerror("samvd", str(exc))

    def _build_vector(self) -> None:
        try:
            cfg = self._config()
            design = build_design(cfg)
            paths = write_outputs(design, self.out.get() or ".")
            lines = ["%s | %s bp | payload %s" % (design.name, format(design.total, ","),
                                                  design.payload)]
            if design.gate:
                lines.append("gate: %s   allele: %s (%s rule)"
                             % ("cleared" if design.gate.cleared else "NOT CLEARED",
                                design.gate.allele, design.gate.rule))
            lines += [""] + ["  [%s] %s" % m for m in design.messages]
            lines += ["", "Files written:"] + ["  " + os.path.abspath(p) for p in paths]
            self._write("\n".join(lines))
        except (ValueError, OSError) as exc:
            messagebox.showerror("samvd", str(exc))

    def run(self) -> None:
        self.root.mainloop()
