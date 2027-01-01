# samvd — statin-associated autoimmune myopathy vector designer

Design gene-therapy vectors for anti-HMGCR immune-mediated necrotizing myopathy, from a
patient's own serology, HLA type and coding sequence, with an eligibility gate applied
before any cassette is laid out.

Built on the CVD lineage: the parts catalogue, builder and exports come from
[CVD](https://github.com/DrigandMossa/CVD), the patient-sequence gate from
[PVD](https://github.com/DrigandMossa/PVD). Standard library only, Python 3.8+.

**Not comfortable with a terminal?** Double-click **`samvd_easy.py`**. A window opens and
asks three questions with the answers to click; nothing has to be typed and nothing has to
be understood in advance. See [the point-and-click window](#the-point-and-click-window) below.

```
samvd_easy.py                       double-click it: point-and-click window  <- start here
python -m samvd --friendly          guided walkthrough in plain language
python -m samvd                     the full designer window
python -m samvd --wizard            answer text prompts for every catalogue choice
python -m samvd --list              show arms, payloads and parts
python -m samvd --example DIR       write a runnable example patient set
python -m samvd --gate ...          run the eligibility gate only, build nothing
```

## The point-and-click window

`samvd_easy.py` is a separate file you double-click. No commands, no typing, no terminal.

Three questions, each with the answers to pick from and each explaining what it changes:
which antibody was found, whether a statin is still being taken, and whether the biopsy
mentioned complement. Then two optional boxes (the CK level, and HLA typing if it exists),
and a file picker for a sequence file if there is one. Then the answer: the three approaches
explained in plain language, ranked for those answers, each with how fast it is, how lasting,
how much of the immune system it touches, what it actually involves, what it will not do, and
the caveats it carries. The ones that do not fit are shown too, with what would change that.
A button saves the design files to the Desktop.

It holds **no logic of its own**. The questions, the answer handling and the save step live in
[`samvd/easy.py`](samvd/easy.py); the window file is widgets. That split is deliberate: a file
that imports tkinter at module scope cannot be imported at all on a machine without tkinter,
so anything inside it is untestable exactly where it is hardest to debug — and this is the
entry point written for the people least able to diagnose a failure. The same split the main
designer window already uses for `gui/state.py`.

Honesty constraints are tested rather than intended: every option value is asserted against
the profile reader's own vocabulary, so the window cannot collect an answer the gate then
rejects; the questions are grepped for jargon (`payload`, `capsid`, `epitope`, `titre`...);
clicking straight through lands every question on "I don't know", which correctly holds back
both target-specific arms rather than clearing them; and the whole source is grepped for any
phrasing that would read as advice to start or stop a medication.

If tkinter is missing it prints the install command for the reader's platform and the
equivalent terminal command, rather than a traceback. If anything else fails it shows the
error in a dialog instead of closing — a double-clicked script that dies usually vanishes
before anything can be read.

## The guided walkthrough

`--friendly` asks a few questions in ordinary language, runs the same eligibility gate the
rest of the tool runs, and then ranks every design with the reasoning attached — including
the refusals, which carry most of the useful information. It will offer to write the design
files for the top suggestion.

```
python -m samvd --friendly
python -m samvd --friendly --auto     # no questions; every answer left as "not known"
```

It is deliberately honest about three things a friendly wrapper makes easy to blur:

- **A sequence file does not choose a therapy.** It is asked for first because people expect
  to be asked, and then the walkthrough says what it does settle (whose allele goes inside
  the payload) and what it does not (which arm suits anyone — that is serology, disease
  activity and biopsy).
- **"I'm not sure" is a real answer to every question**, and the walkthrough says what each
  unknown costs. Every default means *not known*, and the gate stops at *not known* — so
  `--auto`, which takes every default, correctly holds back both antigen-specific arms.
- **Nothing in it advises starting or stopping any medication.** A continuing statin blocks
  the antigen-specific designs, so the walkthrough explains the design precondition and
  says in as many words that whether a particular person stops a particular drug is a
  decision with their own clinician. `test_friendly.py` asserts that no output line reads
  as medication advice.

The ranking itself lives in `samvd/advise.py`, apart from the console, so it is testable:
which arm leads depends on disease activity (an active CK puts the fast arms first, a quiet
one puts the durable arm first), the reason cites the patient's own numbers, and every
blocked design carries both why not and what would change it — a serology repeat, a biopsy
stain, an HLA type.

---

## The problem, stated as instructions

Statin-associated autoimmune myopathy is not statin toxicity. It is an autoimmune disease
that a statin started and that does not stop when the statin does. Four things keep it
running, and they come apart:

| # | Instruction | Where it lives | What rewrites it |
|---|---|---|---|
| 1 | **Antigen availability** — statins upregulate HMGCR, and regenerating fibres express it hardest, so the damage raises the antigen that drives the damage | muscle | statin withdrawal; nothing in this tool |
| 2 | **The CD4 instruction** — an HLA class II restricted helper response against HMGCR, with DRB1\*11:01 the dominant risk allele in European-American and African-American cohorts (PMID 22422616) | lymph node | the **tolerance** arm |
| 3 | **The B-cell instruction** — anti-HMGCR IgG, which is pathogenic rather than incidental: patient IgG transferred into mice produces weakness (PMID 30309969), and titre tracks creatine kinase and strength | marrow, blood | the **deletion** arm |
| 4 | **The effector step** — complement. C5b-9 is deposited on the sarcolemma of fibres that are not yet necrotic, and the passive-transfer weakness is complement-dependent | the fibre surface | the **shield** arm |

Only instruction 2 is an instruction in the sense the request implies. Rewriting it is the
only intervention here that can outlast its own dose, and the only one that leaves the rest
of the immune system intact. It is also the slowest, which is why the designer's recommended
regimens pair it with something that acts on 3 or 4.

**Instruction 1 is not addressed by any arm, and the gate says so with every design.** It
used to be admitted here and only here, which is the wrong place: the README stays behind and
the `.gate.txt` decision trail travels with the design, so the admission is now a finding in
the trail.

### Which arm can be stopped

The three arms are offered as parallel choices and they are not parallel in this respect, so
each design states its own:

| Arm | Can it be stopped? |
|---|---|
| **tolerance** | No. A single AAV dose persists in non-dividing hepatocytes and the change is to the repertoire, which is the point — but an effect that outlasts the dose cannot be withdrawn. Anti-AAV8 titre rises after dosing and closes re-dosing, so it is one attempt |
| **deletion** | No. Ex-vivo deletion of the anti-HMGCR B-cell compartment is permanent, and the receptor is integrated into a T cell that persists and divides |
| **shield** | Yes. It changes no immune instruction, so it lasts as long as the regulator is expressed. That is the trade: the reversible arm is the one that leaves the cause in place |

### What gets measured after the dose

The gate checks the anti-AAV titre at entry, which answers whether the vector arrives. It
does not answer whether the arm worked, so every design carries a monitoring frame and the
reading that counts as that arm failing. For the tolerance arm the failure to look for is the
opposite of tolerance: **priming**, seen as an anti-HMGCR titre at or above twice the
pre-dose baseline, confirmed on a second sample at least four weeks later, in the same assay.
The fold rise is relative because assays are not comparable to each other, and it is a
flagging convention rather than a diagnostic threshold.

### May a statin be resumed?

Re-exposure is the only clinical reason to tolerise rather than shield, so the question gets
an answer even though the answer is no: **it is not an endpoint of this design, and nothing
here supports resuming a statin.** The arm is built to stop the response, not to license the
exposure that started it. A statin upregulates the antigen, so re-exposure is the hardest
test tolerance could be put to, and it would have to be studied deliberately rather than
assumed from a falling titre. Where lipid lowering is still needed, the non-statin agents do
not carry this association.

## The three arms

### tolerance — rewrite the CD4 instruction

Express the autoantigen in hepatocytes, where presentation is tolerogenic by default, so
the HMGCR-specific helper response is re-educated instead of suppressed.

```
samvd --program tolerance --profile patient.txt \
      --patient hmgcr_patient.fasta --reference hmgcr_ref.fasta
```

Payloads: `HMGCR-CD-dead` (lead), `HMGCR-CD-Fc`, `HMGCR-epitope-string`, and
`HMGCR-CD-active`, which exists so the comparison is explicit and which the designer
refuses — see below. AAV8, liver promoter, miR-142 haematopoietic detargeting.

Two things the designer does to the sequence rather than telling you to do them:

- **Cuts the window.** The construct carries residues 460–888 of HMGCR, the catalytic
  domain that carries the autoantibody epitopes, not the whole 2,667 bp gene. A supplied
  CDS too short for the window is refused rather than truncated.
- **Destroys the active site.** Alanine is substituted at each annotated active-site residue
  inside the window, in the emitted GenBank file, where it can be checked by translating it.
  An isolated HMGCR catalytic domain is enzymatically active, so a live one expressed in the
  liver of a patient who was taking a statin is a constitutive cholesterol-synthesis gene
  that cannot be withdrawn once dosed.

### deletion — delete the B-cell instruction

A chimeric autoantibody receptor displays HMGCR itself, so the engineered T cell kills the
anti-HMGCR B cells and leaves the rest of the repertoire alone: the specificity that broad
B-cell depletion gives up.

```
samvd --program deletion --profile patient.txt \
      --patient hmgcr_patient.fasta --reference hmgcr_ref.fasta
```

Lentiviral, VSV-G, MND promoter, ex vivo. The displayed domain keeps its **native** active
site: there is nothing to catalyse on the outside of a T cell, and the receptor has to
present the surface this patient's autoantibody actually binds, so four substituted residues
would risk the epitope for no benefit.

### shield — block the effector step

A complement regulator on the sarcolemma, so the membrane attack complex stops forming on
the fibres the antibody has marked.

```
samvd --program shield --payload CD55-CD59 --profile patient.txt
```

AAVrh74, MHCK7, miR-122 hepatic detargeting. Payloads: `CD59`, `CD55`, `CD55-CD59`. This arm
changes no instruction — the autoantibody keeps being made and keeps binding — so creatine
kinase and strength are the endpoints that can move here and titre is not. It is also the
only arm that does not need to know which autoantibody the patient has, and therefore the
only one available in seronegative disease.

### Regimens

```
samvd --regimen delete+tolerise --profile patient.txt --patient pt.fasta --reference ref.fasta
samvd --regimen shield+tolerise --profile patient.txt
```

`delete+tolerise` emits both vectors in one run, across both backbones. The order is the
point and it is sequential: the receptor needs its target cells present to find them.

---

## The gate

Nothing is laid out until two questions are answered.

### Is this arm aimed at something this patient has?

An antigen-specific vector is built against one antigen. Pointed at a patient whose antibody
is anti-SRP, or who is seronegative, or whose serology was never sent, it is a well-made
vector aimed at nothing — and no check downstream of the antigen choice would say so. So:

- **Serology must name the antigen.** anti-SRP, seronegative and missing all refuse the
  tolerance and deletion arms. The shield arm is unaffected.
- **The statin must be stopped.** A statin still being taken keeps raising the antigen, so it
  blocks the antigen-specific arms outright and warns on the shield.
- **The patient must be able to present the peptides**, where the payload depends on
  restriction. `HMGCR-epitope-string` carries peptides selected for DRB1\*11:01 and
  DRB1\*07:01; in a patient carrying neither, it is an expressed construct with no effect —
  the one failure mode that looks like success on every assay except the clinical one. The
  whole-domain payloads need no typing, because the patient's own antigen-presenting cells
  cut them into whatever their class II can hold.
- **The biopsy must show the effector step** for the shield arm. No sarcolemmal C5b-9 means
  a complement brake has nothing to brake.
- **The vector must arrive.** Anti-AAV neutralising titre above 1:5 blocks an in-vivo arm and
  is irrelevant to the ex-vivo one.
- **The construct's window must contain the epitope this patient's antibody binds.** Reported
  epitopes cluster in the catalytic domain, but that is a property of a cohort and the vector
  is for one person. An unmapped patient gets a warning naming the assumption; a patient
  mapped to the membrane region gets a refusal.

HLA is read for peptide presentation and for nothing else. It is not a diagnostic criterion
here: DRB1\*11:01 is enriched in these patients and absent in plenty of them, so the reports
say so in the text they emit, because a bare "risk allele present" line in a patient record
will be read as a finding.

### Whose sequence goes in?

Two opposite rules, by payload, and the opposition is the point.

| | `identity` — an antigen | `function` — a protein that has to work |
|---|---|---|
| Payloads | the tolerogens, the receptor | CD59, CD55 |
| Preferred allele | **the patient's own** | **the reference** |
| An unclassified variant inside the window | carried: it is an epitope the reference would miss | excluded: an unproven variant is a risk with no upside |
| Why | the construct is built to be recognised, and it is deliberately dead, so there is no function to compromise | the construct is built to work, and a complement regulator that half-works protects nothing |

A tolerogen built from the reference leaves a patient's private epitope standing, which is an
intact instruction. A CD59 built from an unproven patient allele is a fibre left unprotected.
Collapsing the two into one default would be wrong in one direction or the other for half the
catalogue, and wrong invisibly. The gate reports which rule it applied, every run.

## Patient profile

One `key: value` per line. Every reader fails closed: an unknown field is an error, an
unrecognised value is an error, and every default means *not known* — which the gate treats
as a reason to stop, not a reason to proceed.

```
antibody: anti-HMGCR          # anti-HMGCR / anti-SRP / seronegative / unknown
titer: 180 CU
ck: 6400
hla-drb1: 11:01,03:01         # both fields required; DRB1*11 alone is refused
statin: stopped               # ongoing / stopped / never / unknown
biopsy-c5b9: present          # present / absent / not-done
aav-nab: 2
epitope-domain: catalytic     # catalytic / membrane / unmapped
note: statin withdrawn 10 weeks ago
```

## VCF input and healthy-versus-affected comparison

```bash
python -m samvd --vcf patient.vcf.gz --normal-sample BLOOD --affected-sample MUSCLE
python -m samvd --vcf affected.vcf --normal-vcf healthy.vcf
```

A VCF (plain or gzip) can hold both samples of one patient, or an affected-sample VCF can be paired with
`--normal-vcf`. Gene and protein change come from SnpEff `ANN`, VEP `CSQ`, ANNOVAR `refGene` fields or `GENEINFO`,
so annotate the file first. The report lists, for HMGCR and the shield genes samvd knows (CD55, CD59), each
variant as **only in the affected sample**, **inherited**, or **inherited with heterozygosity lost**; it also
lists other protein-changing variants that appear only in the affected sample. A healthy sample with too little
depth (`--min-depth`, default 10) claims nothing. With one sample nothing is called acquired.

A VCF lists differences but does not supply a coding sequence, so this comparison does not change a design and
does not bypass the gate. Where the VCF carries ClinVar significance, a `<sample>_classify.tsv` is written that
`--classify` can read. It is taken from the file, not judged by samvd, it lists only translatable values
(conflicting or missing ones stay unclassified), and its positions are those of the annotator's transcript, so
check them against the payload isoform first. HLA type is not read from a VCF; use the patient profile.

## Options

| Option | What it does |
|---|---|
| `--program` | `tolerance`, `deletion`, `shield` |
| `--payload` | payload key; default depends on the arm |
| `--regimen` | `delete+tolerise`, `shield+tolerise` |
| `--profile FILE` | the patient profile above |
| `--patient FILE` / `--reference FILE` | patient and reference CDS (HMGCR for the antigen arms) |
| `--classify FILE` | TSV of `variant<TAB>classification`; decides the allele for a functional payload, recorded but not decisive for an antigen payload |
| `--vcf FILE` | compare a VCF (plain or gzip); with `--normal-sample` and `--affected-sample`, or `--normal-vcf`, `--vcf-filtered`, `--min-depth N`; reports and exits |
| `--bins FILE` | TSV of `bin_id<TAB>variant[,variant...]`: the qualified haplotype panel |
| `--catalytic-start N` | move the catalytic-domain boundary in the region map and the window |
| `--capsid` / `--promoter` / `--polya` / `--detarget` | cassette parts; defaults depend on the arm |
| `--marker` / `--hinge` / `--costim` | deletion arm only |
| `--sc` | self-complementary AAV; halves the budget to about 2.4 kb |
| `--override ID=SEQ` | replace a placeholder element with a verified sequence or file |
| `--gate` | run the gate and print the decision trail, build nothing |
| `--strict` | exit 1 if any design check reports an error |

`--gate` validates every catalogue choice the build would validate. A dry run that passes
where the real run fails is worse than no dry run.

## Outputs

Five files per vector: `.gb` (GenBank, with the allele and the gate decision in the header
comments), `.fasta`, `.svg` (linear map), `.txt` (summary and every design check), and
`.gate.txt` — the decision trail, the profile as supplied, both rule sets, the payload
reference, and the sources the design leans on.

## Sources

Two published findings carry weight in the gate's reasoning, and both are named where they
are used rather than left as background:

- **Patient IgG is pathogenic.** In vivo pathogenicity of IgG from patients with anti-SRP or
  anti-HMGCR autoantibodies in immune-mediated necrotising myopathy. *Annals of the Rheumatic
  Diseases* 2019;78(1):131, first published 11 October 2018. PMID 30309969.
- **DRB1\*11:01 is the dominant class II association.** Mammen AL, Gaudet D, Brisson D,
  Christopher-Stine L, Lloyd TE, Leffell MS, Zachary AA. Increased frequency of DRB1\*11:01 in
  anti-HMG-CoA reductase-associated autoimmune myopathy. *Arthritis Care & Research (Hoboken)*
  2012;64(8):1233-1237. PMID 22422616.

Each risk allele in the library carries the population its association was reported in, rather
than sitting in a flat list, because an association found in one population says nothing about
a patient from another and a peptide concatemer is a bet on restriction. An allele whose
cohort this library has not traced says `untraced` rather than borrowing one of the citations
above.

## What this is not

A research design tool. Library elements use typical lengths and are written as runs of N
until verified sequences are supplied. **Residue numbers, domain boundaries, epitope windows
and HLA associations are library defaults to confirm against the RefSeq record and the
current literature — they are not findings about any patient.** The active-site annotation in
particular decides where the designer substitutes alanine: check it before synthesis, because
an inactivation that misses leaves a live enzyme and one that lands on a structural residue
can cost the epitope its fold.

Producing virus requires institutional biosafety approval. A clinical product requires GMP
manufacturing, preclinical safety data and regulatory authorization. Nothing here is a
clinical protocol or a treatment recommendation, and no arm in it has been tested in this
disease in anyone.

Further notes in [`docs/`](docs/): [start here](docs/start-here.md),
[the tolerance programme](docs/tolerance-program.md),
[why there is no knockdown arm](docs/why-no-knockdown.md).

## Tests

```
python -m pytest tests/ -q
```
