#!/usr/bin/env python3
"""samvd_easy.py - the point-and-click version. Double-click this file to open it.

No typing, no terminal, no commands. A window opens, asks a handful of questions in
ordinary language with the answers to pick from, and then explains which gene-therapy
designs fit and why - in language written for someone who has never read a genetics paper.

This is a companion to the main tool rather than a replacement: it drives the same
eligibility gate and the same ranking (samvd/advise.py), so it cannot suggest anything the
full designer would refuse. What it adds is that nothing has to be typed and nothing has to
be understood in advance.

If double-clicking does nothing, your computer may not be set to open .py files. Opening a
terminal in this folder and running `python3 samvd_easy.py` does the same thing.

WHAT THIS IS NOT: a research design tool, not medical advice, and not a treatment. None of
the three approaches here has been tested in this disease in anyone. Designing a vector is
the first step of a long laboratory road.
"""

import os
import sys
import traceback

# Double-clicking a script can start it with the working directory somewhere else entirely,
# so the package next to this file is found explicitly rather than hoped for.
HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

NO_TK = """Could not open the window, because this Python has no tkinter.

tkinter is the part of Python that draws windows. It normally comes with Python, but some
Linux installations keep it separate.

  Debian, Ubuntu, Mint:   sudo apt install python3-tk
  Fedora:                 sudo dnf install python3-tkinter
  macOS, Windows:         reinstall Python from python.org, which includes it

Everything this window does can also be done without it, by running:

  python3 -m samvd --friendly
"""

NO_PACKAGE = """Could not find the samvd package.

samvd_easy.py has to sit in the same folder as the 'samvd' folder. If you moved it out,
move it back - or keep the whole downloaded folder together.

Looked in: %s
"""


def _die(message):
    """Say what went wrong in a window if possible, and on the console regardless.

    A double-clicked script that fails usually closes before anything can be read, which
    leaves someone with no idea what happened. This is the one place where showing the same
    message twice is right.
    """
    print(message, file=sys.stderr)
    try:
        import tkinter as tk
        from tkinter import messagebox
        root = tk.Tk()
        root.withdraw()
        messagebox.showerror("samvd", message)
        root.destroy()
    except Exception:
        pass
    return 1


try:
    import tkinter as tk
    from tkinter import filedialog, font as tkfont, messagebox, ttk
except ImportError:
    sys.exit(_die(NO_TK))

try:
    from samvd.advise import (AT_A_GLANCE, LIMITS, PLAIN, identify_gene, plain_warning,
                              recommend, suggest_regimen)
    from samvd.easy import (QUESTIONS, build_and_save, build_profile, default_answers,
                            describe_ck, parse_ck, parse_hla)
    from samvd.model import Config
    from samvd.parts.immunology import CK_ACTIVE
    from samvd.parts.payloads import TARGET
    from samvd.parts.programs import PROGRAMS, REGIMENS
    from samvd.patient.parse import read_arg, select_cds
    from samvd.seqops import clean_sequence
    from samvd.version import __version__
except ImportError:
    sys.exit(_die(NO_PACKAGE % HERE))


INK = "#1b1b1b"
MUTED = "#5a5a5a"
GOOD = "#15803d"
ALSO = "#1d4ed8"
NOPE = "#9a3412"
LINE = "#d4d4d4"
PAPER = "#ffffff"
TINT = "#f4f6f8"


class Wizard:
    def __init__(self, root):
        self.root = root
        self.root.title("samvd %s - which gene therapy designs fit?" % __version__)
        self.root.geometry("900x700")
        self.root.minsize(760, 560)
        self.root.configure(bg=PAPER)

        self.answers = default_answers()
        self.patient_seq = ""
        self.reference_seq = ""
        self.gene = ""
        self.ck = None
        self.hla = []
        self.recs = []
        self.cfg = None
        self.page = 0

        self._fonts()
        self._chrome()
        self.pages = [self._p_welcome, self._p_sequence, self._p_question,
                      self._p_question, self._p_question, self._p_ck, self._p_hla,
                      self._p_results]
        self._question_for_page = {2: 0, 3: 1, 4: 2}
        self.show(0)

    # ---- look ---------------------------------------------------------
    def _fonts(self):
        base = tkfont.nametofont("TkDefaultFont").actual()["family"]
        self.f_title = tkfont.Font(family=base, size=19, weight="bold")
        self.f_head = tkfont.Font(family=base, size=14, weight="bold")
        self.f_body = tkfont.Font(family=base, size=12)
        self.f_small = tkfont.Font(family=base, size=11)
        self.f_opt = tkfont.Font(family=base, size=13, weight="bold")
        self.f_mono = tkfont.Font(family="Courier", size=11)

    def _chrome(self):
        self.header = tk.Frame(self.root, bg=PAPER)
        self.header.pack(fill="x", padx=28, pady=(22, 0))
        self.step = tk.Label(self.header, text="", font=self.f_small, fg=MUTED, bg=PAPER)
        self.step.pack(anchor="w")

        self.body = tk.Frame(self.root, bg=PAPER)
        self.body.pack(fill="both", expand=True, padx=28, pady=(6, 0))

        tk.Frame(self.root, bg=LINE, height=1).pack(fill="x", pady=(14, 0))
        bar = tk.Frame(self.root, bg=PAPER)
        bar.pack(fill="x", padx=28, pady=16)
        self.b_back = ttk.Button(bar, text="< Back", command=self.back)
        self.b_back.pack(side="left")
        self.b_next = ttk.Button(bar, text="Next >", command=self.next)
        self.b_next.pack(side="right")
        self.b_extra = ttk.Button(bar, text="", command=lambda: None)
        self.b_extra.pack(side="right", padx=(0, 10))
        self.b_extra.pack_forget()

    def _clear(self):
        for w in self.body.winfo_children():
            w.destroy()

    def _title(self, text):
        tk.Label(self.body, text=text, font=self.f_title, fg=INK, bg=PAPER,
                 wraplength=800, justify="left").pack(anchor="w", pady=(0, 10))

    def _para(self, text, font=None, fg=None, pady=(0, 10), indent=0):
        tk.Label(self.body, text=text, font=font or self.f_body, fg=fg or INK, bg=PAPER,
                 wraplength=800 - indent, justify="left").pack(anchor="w", pady=pady,
                                                               padx=(indent, 0))

    def _scroller(self):
        """A scrollable area, since results can be longer than any window."""
        wrap = tk.Frame(self.body, bg=PAPER)
        wrap.pack(fill="both", expand=True)
        canvas = tk.Canvas(wrap, bg=PAPER, highlightthickness=0)
        bar = ttk.Scrollbar(wrap, orient="vertical", command=canvas.yview)
        inner = tk.Frame(canvas, bg=PAPER)
        canvas.configure(yscrollcommand=bar.set)
        canvas.pack(side="left", fill="both", expand=True)
        bar.pack(side="right", fill="y")
        window = canvas.create_window((0, 0), window=inner, anchor="nw")

        def resize(_event=None):
            canvas.configure(scrollregion=canvas.bbox("all"))
            canvas.itemconfigure(window, width=canvas.winfo_width())
        inner.bind("<Configure>", resize)
        canvas.bind("<Configure>", resize)

        def wheel(event):
            # bind_all would outlive this canvas and raise once the page changed, so the
            # binding is attached while the pointer is over the area and dropped on leaving.
            if not canvas.winfo_exists():
                return
            step = -1 if getattr(event, "num", 0) == 4 or getattr(event, "delta", 0) > 0 else 1
            canvas.yview_scroll(step, "units")

        def grab(_event=None):
            for sequence in ("<MouseWheel>", "<Button-4>", "<Button-5>"):
                canvas.bind_all(sequence, wheel)

        def release(_event=None):
            for sequence in ("<MouseWheel>", "<Button-4>", "<Button-5>"):
                canvas.unbind_all(sequence)
        canvas.bind("<Enter>", grab)
        canvas.bind("<Leave>", release)
        inner.bind("<Destroy>", release)
        return inner

    # ---- navigation ---------------------------------------------------
    def show(self, index):
        self.page = max(0, min(index, len(self.pages) - 1))
        self._clear()
        self.b_extra.pack_forget()
        # The results page rebinds this button, so the command is restored on every page
        # change: otherwise Next on an earlier page still ran "Start again".
        self.b_next.configure(text="Next >", state="normal", command=self.next)
        self.b_back.configure(state="normal" if self.page else "disabled")
        total = len(self.pages) - 1
        self.step.configure(text="" if self.page == 0 else
                            ("Step %d of %d" % (self.page, total)))
        self.pages[self.page]()

    def next(self):
        if not self._save_page():
            return
        if self.page == len(self.pages) - 2:
            self._compute()
        self.show(self.page + 1)

    def back(self):
        self.show(self.page - 1)

    def _save_page(self):
        """Collect the current page's answer.  Returns False to stay put."""
        if self.page in self._question_for_page:
            q = QUESTIONS[self._question_for_page[self.page]]
            self.answers[q["key"]] = self.choice.get()
        elif self.pages[self.page] == self._p_sequence:
            # Someone who pastes a path into the box instead of using the button has given
            # the same answer, and ignoring it would silently fall back to the reference
            # sequence while their path sat visible on screen.
            typed = self.seq_var.get().strip()
            if typed and not self.patient_seq:
                if not self._load_sequence(typed):
                    return False
            typed_ref = self.ref_var.get().strip()
            if typed_ref and self.patient_seq and not self.reference_seq:
                try:
                    self.reference_seq = read_arg(typed_ref)
                except (ValueError, OSError) as exc:
                    messagebox.showwarning(
                        "samvd", "The reference file could not be read:\n\n%s\n\nClear "
                                 "the box to carry on without it." % exc)
                    return False
        elif self.pages[self.page] == self._p_ck:
            try:
                self.ck = parse_ck(self.ck_var.get())
            except ValueError as exc:
                messagebox.showwarning("samvd", str(exc))
                return False
        elif self.pages[self.page] == self._p_hla:
            try:
                self.hla = parse_hla(self.hla_var.get())
            except ValueError as exc:
                messagebox.showwarning("samvd", "%s\n\nOr leave the box empty - most "
                                                "people have not had this test." % exc)
                return False
        return True

    # ---- pages --------------------------------------------------------
    def _p_welcome(self):
        self._title("Which gene therapy designs fit, and why")
        self._para("This program is about one specific muscle disease: the kind driven by "
                   "antibodies against a protein called HMGCR, which can be set off by "
                   "taking a statin and which does not go away when the statin is stopped.")
        self._para("There are three different approaches to treating it with gene therapy. "
                   "They are not three versions of the same idea - they do genuinely "
                   "different things, at different speeds, and which ones apply depends on a "
                   "few test results rather than on preference.")
        self._para("Answer a handful of questions and you will get all three explained, "
                   "ranked for your situation, with the reasoning for each - including the "
                   "ones that do not fit, which is often the more useful half.")

        box = tk.Frame(self.body, bg=TINT, highlightbackground=LINE, highlightthickness=1)
        box.pack(fill="x", pady=(14, 8))
        tk.Label(box, text="Please read this before going on", font=self.f_head, fg=NOPE,
                 bg=TINT).pack(anchor="w", padx=16, pady=(14, 6))
        for line in [
            "These are designs, not treatments. None of these three approaches has been "
            "tested in this disease in anyone, anywhere. A design is the first step of a "
            "long laboratory and regulatory road - it is not something that can be "
            "obtained or asked for.",
            "This is not medical advice and cannot replace your doctor. It does not know "
            "your history, and it will never suggest starting or stopping any medication.",
            "Treatments for this disease do already exist, and they are well established. "
            "They are not these. That is a conversation for your neurologist.",
            "Nothing you type is sent anywhere. It stays on this computer.",
        ]:
            tk.Label(box, text="•  " + line, font=self.f_small, fg=INK, bg=TINT,
                     wraplength=780, justify="left").pack(anchor="w", padx=16, pady=(0, 8))
        self.b_next.configure(text="I understand - start >")

    def _p_sequence(self):
        self._title("Do you have a genetic sequence file?")
        self._para("If you have had genetic testing you may have been given a FASTA file: a "
                   "plain text file that starts with a line beginning with '>'. It can be "
                   "for HMGCR, or for CD59 or CD55.")
        self._para("Most people do not have one, and you do not need one. Everything works "
                   "without it. Click Next to skip.", fg=MUTED)

        row = tk.Frame(self.body, bg=PAPER)
        row.pack(fill="x", pady=(8, 6))
        self.seq_var = tk.StringVar(value="")
        tk.Entry(row, textvariable=self.seq_var, font=self.f_small, width=62).pack(
            side="left", ipady=4)
        ttk.Button(row, text="Choose a file...", command=self._pick_sequence).pack(
            side="left", padx=10)

        self.seq_note = tk.Label(self.body, text="", font=self.f_small, fg=MUTED, bg=PAPER,
                                 wraplength=800, justify="left")
        self.seq_note.pack(anchor="w", pady=(4, 0))

        ref = tk.Frame(self.body, bg=PAPER)
        ref.pack(fill="x", pady=(16, 6))
        self.ref_label = tk.Label(ref, text="", font=self.f_small, fg=INK, bg=PAPER,
                                  wraplength=800, justify="left")
        self.ref_label.pack(anchor="w")
        self.ref_row = tk.Frame(self.body, bg=PAPER)
        self.ref_var = tk.StringVar(value="")

    def _pick_sequence(self):
        path = filedialog.askopenfilename(
            title="Choose your sequence file",
            filetypes=[("Sequence files", "*.fasta *.fa *.fna *.txt *.seq"),
                       ("All files", "*.*")])
        if not path:
            return
        self.seq_var.set(path)
        self._load_sequence(path)

    def _load_sequence(self, path):
        """Read and identify a sequence file.  Returns True if the page may be left.

        Every outcome here is survivable: an unreadable or unrecognised file leaves the
        design on the reference sequence, which is a normal starting point, so this never
        blocks progress - it only explains.
        """
        self.patient_seq = self.reference_seq = self.gene = ""
        try:
            text = read_arg(path)
        except (ValueError, OSError) as exc:
            self.seq_note.configure(text="That file could not be read: %s\nCarrying on "
                                         "without it is fine - just click Next." % exc,
                                    fg=NOPE)
            return True
        cleaned, _dropped = clean_sequence(select_cds(text, TARGET["gene"])[0])
        if not cleaned:
            self.seq_note.configure(
                text="No DNA could be read from that file. It may be a protein sequence, or "
                     "a spreadsheet or compressed file rather than plain text. Carrying on "
                     "without it is fine - click Next.", fg=NOPE)
            return True
        header = text.lstrip().split("\n", 1)[0] if text.lstrip().startswith(">") else ""
        gene, note = identify_gene(cleaned, header)
        if not gene:
            self.seq_note.configure(
                text="%s\nSince the gene could not be identified it is safer not to use it. "
                     "Click Next to carry on with the standard reference version." % note,
                fg=NOPE)
            return True
        self.gene = gene
        self.patient_seq = text
        self.seq_note.configure(text="Read this as %s. %s" % (gene, note), fg=GOOD)
        self.ref_label.configure(
            text="To use your own copy, the program also needs the standard reference copy "
                 "of %s to compare it against - otherwise there is no way to tell which "
                 "parts of yours differ, and it will not guess. If you do not have one, "
                 "click Next and the reference version is used throughout; nothing else "
                 "changes." % gene)
        if not self.ref_row.winfo_ismapped():
            self.ref_row.pack(fill="x", pady=(6, 0))
            tk.Entry(self.ref_row, textvariable=self.ref_var, font=self.f_small,
                     width=62).pack(side="left", ipady=4)
            ttk.Button(self.ref_row, text="Choose reference...",
                       command=self._pick_reference).pack(side="left", padx=10)
        return True

    def _pick_reference(self):
        path = filedialog.askopenfilename(title="Choose the reference sequence file")
        if not path:
            return
        self.ref_var.set(path)
        try:
            self.reference_seq = read_arg(path)
        except (ValueError, OSError) as exc:
            messagebox.showwarning("samvd", "That file could not be read: %s" % exc)
            self.reference_seq = ""

    def _p_question(self):
        q = QUESTIONS[self._question_for_page[self.page]]
        self._title(q["title"])
        for para in q["help"].split("\n\n"):
            self._para(para, font=self.f_small, fg=MUTED, pady=(0, 8))
        self.choice = tk.StringVar(value=self.answers.get(q["key"], q["options"][-1][0]))
        for value, label, blurb in q["options"]:
            card = tk.Frame(self.body, bg=PAPER)
            card.pack(fill="x", pady=4)
            tk.Radiobutton(card, text=label, value=value, variable=self.choice,
                           font=self.f_opt, bg=PAPER, fg=INK, anchor="w",
                           activebackground=PAPER, selectcolor=PAPER).pack(anchor="w")
            tk.Label(card, text=blurb, font=self.f_small, fg=MUTED, bg=PAPER,
                     wraplength=740, justify="left").pack(anchor="w", padx=(26, 0))

    def _p_ck(self):
        self._title("What was your most recent CK level?")
        self._para("CK, or creatine kinase, is a muscle enzyme that leaks into the blood "
                   "when muscle fibres break down. It is on most routine blood panels and "
                   "it is usually the number a neurologist watches in this disease.")
        self._para("It decides the ORDER of the three approaches. A high level means muscle "
                   "is being destroyed right now, and the longest-lasting approach is also "
                   "the slowest - so something faster has to come first. A low level means "
                   "there is time to use the durable one.")
        self._para("Leave the box empty if you do not have it. That is a normal answer, and "
                   "the result will say what it changed.", fg=MUTED)
        row = tk.Frame(self.body, bg=PAPER)
        row.pack(anchor="w", pady=(10, 4))
        self.ck_var = tk.StringVar(value="" if self.ck is None else ("%g" % self.ck))
        tk.Entry(row, textvariable=self.ck_var, font=self.f_head, width=12).pack(
            side="left", ipady=5)
        tk.Label(row, text="  U/L      (for example: 6400)", font=self.f_small, fg=MUTED,
                 bg=PAPER).pack(side="left")
        self._para("For scale: a typical healthy result is under about 200. In this disease "
                   "it is often in the thousands, sometimes above 10,000. This program "
                   "treats %g and above as 'active'." % CK_ACTIVE,
                   font=self.f_small, fg=MUTED, pady=(10, 0))
        self.ck_note = tk.Label(self.body, text=describe_ck(self.ck), font=self.f_small,
                                fg=MUTED, bg=PAPER, wraplength=800, justify="left")
        self.ck_note.pack(anchor="w", pady=(6, 0))
        self.ck_var.trace_add("write", lambda *_a: self._ck_echo())

    def _ck_echo(self):
        """Echo the level back in words as it is typed, so a mistyped 64000 is visible."""
        try:
            self.ck_note.configure(text=describe_ck(parse_ck(self.ck_var.get())))
        except ValueError:
            self.ck_note.configure(text="That does not look like a number yet.")

    def _p_hla(self):
        self._title("Have you had HLA tissue typing?")
        self._para("HLA type is a description of part of your immune system. It is sometimes "
                   "tested before a transplant or for certain drug reactions, but most "
                   "people have never had it done - so leaving this empty is the normal "
                   "answer.")
        self._para("It is read here for exactly one narrow purpose: one of the design "
                   "options uses selected fragments of the protein rather than the whole "
                   "thing, and whether those fragments can be shown to your immune system "
                   "at all depends on your type. It is NOT used to judge whether you have "
                   "this disease - that is what the antibody test and the biopsy are for.")
        row = tk.Frame(self.body, bg=PAPER)
        row.pack(anchor="w", pady=(10, 4))
        tk.Label(row, text="HLA-DRB1: ", font=self.f_body, fg=INK, bg=PAPER).pack(side="left")
        self.hla_var = tk.StringVar(value=", ".join(a.replace("DRB1*", "")
                                                    for a in self.hla))
        tk.Entry(row, textvariable=self.hla_var, font=self.f_head, width=20).pack(
            side="left", ipady=5)
        tk.Label(row, text="  (for example: 11:01, 03:01)", font=self.f_small, fg=MUTED,
                 bg=PAPER).pack(side="left")
        self._para("Both numbers are needed, as in 11:01. Types that share the first number "
                   "can behave differently, so a single number cannot be used.",
                   font=self.f_small, fg=MUTED, pady=(10, 0))
        self.b_next.configure(text="See my results >")

    # ---- the answer ---------------------------------------------------
    def _compute(self):
        profile = build_profile(self.answers, ck=self.ck, hla=self.hla)
        self.cfg = Config(profile=profile, patient_seq=self.patient_seq,
                          reference_seq=self.reference_seq)
        self.recs = recommend(self.cfg)

    def _p_results(self):
        fits = [r for r in self.recs if r.status in ("recommended", "possible")]
        blocked = [r for r in self.recs if r.status == "blocked"]
        self._title("What fits your situation, and why")

        if not fits:
            self._para("None of the three approaches clears on the answers you gave. That is "
                       "a real answer rather than a failure - and the reasons below each say "
                       "what would change it.", font=self.f_head, fg=NOPE)
        else:
            lead = fits[0]
            self._para("Best fit for your answers: %s."
                       % PROGRAMS[lead.arm]["name"].split(" (")[0],
                       font=self.f_head, fg=GOOD, pady=(0, 4))

        pane = self._scroller()
        shown = set()
        rank = 0
        for r in fits:
            if r.arm in shown:
                continue
            shown.add(r.arm)
            rank += 1
            self._card(pane, r, "BEST FIT" if rank == 1 else "ALSO FITS",
                       GOOD if rank == 1 else ALSO)
        shown_blocked = set()
        for r in blocked:
            if r.arm in shown_blocked:
                continue
            lead = next((x for x in blocked if x.arm == r.arm
                         and x.payload == PROGRAMS[x.arm]["default"]), r)
            shown_blocked.add(r.arm)
            self._card(pane, lead, "DOES NOT FIT, as things stand", NOPE)

        pair = suggest_regimen(self.recs, self.cfg)
        if pair:
            name, why = pair
            box = tk.Frame(pane, bg=TINT, highlightbackground=LINE, highlightthickness=1)
            box.pack(fill="x", pady=(6, 14))
            tk.Label(box, text="Two of them together may beat any one alone",
                     font=self.f_head, fg=INK, bg=TINT, wraplength=760,
                     justify="left").pack(anchor="w", padx=14, pady=(12, 4))
            tk.Label(box, text=REGIMENS[name]["name"], font=self.f_body, fg=INK, bg=TINT,
                     wraplength=760, justify="left").pack(anchor="w", padx=14)
            tk.Label(box, text=why, font=self.f_small, fg=INK, bg=TINT, wraplength=760,
                     justify="left").pack(anchor="w", padx=14, pady=(6, 14))

        closing = tk.Label(
            pane,
            text="Worth repeating: these are designs, not available treatments, and nothing "
                 "here is medical advice. What this is useful for is understanding why the "
                 "different approaches exist and what each one would and would not address "
                 "- which is a reasonable thing to take to a specialist in immune-mediated "
                 "muscle disease.",
            font=self.f_small, fg=MUTED, bg=PAPER, wraplength=780, justify="left")
        closing.pack(anchor="w", pady=(10, 20))

        self.b_next.configure(text="Start again", command=self._restart)
        if fits:
            self.b_extra.configure(text="Save the design files...", command=self._save)
            self.b_extra.pack(side="right", padx=(0, 10))

    def _card(self, parent, rec, badge, colour):
        card = tk.Frame(parent, bg=PAPER, highlightbackground=LINE, highlightthickness=1)
        card.pack(fill="x", pady=7)
        head = tk.Frame(card, bg=PAPER)
        head.pack(fill="x", padx=14, pady=(12, 2))
        tk.Label(head, text=badge, font=self.f_small, fg=colour, bg=PAPER).pack(anchor="w")
        tk.Label(head, text=PROGRAMS[rec.arm]["name"].split(" (")[0], font=self.f_head,
                 fg=INK, bg=PAPER).pack(anchor="w")

        def para(text, fg=INK, font=None, pad=(0, 6)):
            tk.Label(card, text=text, font=font or self.f_small, fg=fg, bg=PAPER,
                     wraplength=740, justify="left").pack(anchor="w", padx=14, pady=pad)

        para(PLAIN[rec.arm], font=self.f_body)

        if rec.status == "blocked":
            for b in rec.blockers[:2]:
                para("Why it does not fit: " + plain_warning(b), fg=NOPE)
            for u in rec.unblock[:3]:
                para("What would change this: " + u, fg=ALSO)
        else:
            why = rec.reason.split("\n\n", 1)
            if len(why) > 1:
                para("Why it is ranked here: " + why[1].split("\n\n")[0])
            g = AT_A_GLANCE[rec.arm]
            grid = tk.Frame(card, bg=TINT)
            grid.pack(fill="x", padx=14, pady=(4, 8))
            for label, key in (("How fast", "speed"), ("How lasting", "lasting"),
                               ("How much it touches", "reach"), ("What it involves", "how")):
                line = tk.Frame(grid, bg=TINT)
                line.pack(fill="x", padx=10, pady=4)
                tk.Label(line, text=label, font=self.f_small, fg=MUTED, bg=TINT,
                         width=20, anchor="w").pack(side="left")
                tk.Label(line, text=g[key], font=self.f_small, fg=INK, bg=TINT,
                         wraplength=540, justify="left").pack(side="left")
            para("What it will not do: " + LIMITS[rec.arm], fg=MUTED)
            caveats = [t for lv, t in (rec.gate.findings if rec.gate else [])
                       if lv == "warn"]
            for c in caveats[:3]:
                para("Worth knowing: " + plain_warning(c), fg=MUTED)
        tk.Frame(card, bg=PAPER, height=4).pack()

    # ---- saving -------------------------------------------------------
    def _save(self):
        fits = [r for r in self.recs if r.status in ("recommended", "possible")]
        if not fits:
            return
        top = fits[0]
        home = os.path.join(os.path.expanduser("~"), "Desktop")
        start = home if os.path.isdir(home) else os.path.expanduser("~")
        folder = filedialog.askdirectory(
            title="Where should the design files go?", initialdir=start)
        if not folder:
            return
        outdir = os.path.join(folder, "samvd design - %s" % top.payload)
        try:
            paths = build_and_save(top, self.cfg, outdir)
        except (ValueError, OSError) as exc:
            messagebox.showerror("samvd", "The files could not be written:\n\n%s" % exc)
            return
        messagebox.showinfo(
            "samvd",
            "Five files were saved to:\n\n%s\n\n"
            "The one worth opening first is the file ending .gate.txt - it lists every "
            "check the program made, in order, with the reasoning. The file ending .gb is "
            "the design itself, in the format a molecular biologist would expect.\n\n"
            "These are design files for a laboratory. They are not a prescription and not a "
            "treatment plan." % os.path.abspath(outdir))
        _ = paths

    def _restart(self):
        self.answers, self.ck, self.hla = default_answers(), None, []
        self.patient_seq = self.reference_seq = self.gene = ""
        self.recs, self.cfg = [], None
        self.b_next.configure(command=self.next)
        self.show(0)


def main():
    try:
        root = tk.Tk()
    except Exception as exc:
        return _die("Could not open a window: %s\n\nIf you are on a computer with no "
                    "screen, or connected remotely, there may be no display available.\n\n"
                    "The same thing can be done without a window by running:\n"
                    "  python3 -m samvd --friendly" % exc)
    try:
        Wizard(root)
        root.mainloop()
    except Exception:
        return _die("Something went wrong:\n\n%s" % traceback.format_exc())
    return 0


if __name__ == "__main__":
    sys.exit(main())
