# The guided walkthrough

`python -m samvd --friendly`

The rest of the tool assumes you know which arm you want. This asks instead, in ordinary
language, and explains every answer.

## What it does

Three questions' worth of input, one ranked answer:

1. **Your sequence file, if you have one.** Identified by translated length — 888 residues
   is HMGCR, 128 is CD59, 381 is CD55 — then the walkthrough says what it settles. The
   length is trusted over the description line, because the length is a property of the
   sequence and the header is whatever someone typed; a header naming a gene whose length
   does not match gets a warning rather than trust.
2. **The results that actually decide it:** which antibody, the enzyme level, the statin,
   the biopsy stain, and the HLA type if it exists. Five questions, each explaining what it
   changes, with "I'm not sure" offered explicitly.
3. **The ranked designs**, each with what it does, why it is ranked there for this person,
   what it will not do, and the caveats it carries — then an offer to write the files.

## Why the ranking is a separate module

`samvd/advise.py` holds the ranking and the explanations; `samvd/friendly.py` holds only the
console. The same reason `gui/state.py` is separate from `gui/app.py`: the part that can be
wrong should be testable without a terminal or a display. `advise.py` also calls the real
gate rather than reimplementing it, so a recommendation cannot clear something the designer
would refuse — `test_nothing_clears_here_that_the_designer_would_refuse` pins that against
every payload.

## What decides the order

Disease activity, because it decides which trade-off matters:

| Enzyme level | Order | Why |
|---|---|---|
| At or above 1,000 U/L | shield, deletion, tolerance | Fibres are being destroyed now; the durable arm is also the slowest and cannot reach that. |
| Below 1,000 U/L | tolerance, deletion, shield | Nothing is being destroyed this week, which is exactly when the slow, durable, least invasive arm makes most sense. |
| Not supplied | tolerance, shield, deletion | Ranked without it, and the walkthrough names it as the cheapest thing that would change the ordering. |

Within an arm the lead payload outranks its alternatives, and each alternative carries a
one-line note on what it trades.

Where a fast arm and tolerance both clear in active disease, the walkthrough suggests the
two-vector regimen and says why for this person specifically — the point being that the
pairing exists because neither arm alone covers both the timescale and the durability.

## The three honesty constraints

A friendly wrapper is where these get lost, so they are tested rather than merely intended.

**A sequence file cannot choose a therapy.** The arms are chosen by serology, activity and
biopsy; the sequence decides only whose allele goes inside the payload. A tool that accepts
a FASTA and prints a therapy implies otherwise, so `what_the_sequence_decides` states both
halves — and it states the two *opposite* allele rules correctly, since for an antigen
payload your own copy is preferred and for a complement regulator the reference is.

**Unknown is not fine.** Every default means not known and the gate stops there. `--auto`
takes every default, so it correctly refuses both antigen-specific arms and names the
antibody test as the missing piece; `test_auto_mode_defaults_to_not_known_rather_than_to_fine`
asserts that, because a walkthrough whose defaults quietly cleared everything would be worse
than no walkthrough.

**No medication advice.** Continued statin exposure keeps raising the antigen, so it blocks
the antigen-specific arms. The walkthrough explains that as a design precondition and says
plainly that the decision belongs to the reader and their doctor. A test greps the entire
output for phrasings that would read as advice.

## Jargon

Gate findings are written for someone who knows what a haplotype and a release panel are.
`PLAIN_WARNINGS` in `advise.py` maps the ones a reader will actually meet onto plain
language, and `plain_warning` falls back to the gate's own words for anything unmapped —
failing unhelpfully technical rather than failing silent. A test walks the warnings every
default path can raise and asserts each has a plain form, so a new warning that would reach
a patient-facing line in jargon fails the suite.
