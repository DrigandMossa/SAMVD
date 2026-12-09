# The tolerance programme

The only arm that rewrites anything, and the slowest.

## Why the liver

Hepatocyte-restricted expression of an antigen is tolerogenic rather than immunogenic. The
same antigen expressed by professional antigen-presenting cells primes instead — the opposite
of the intent — which is why two cassette features are close to load-bearing rather than
optional:

- **A liver-specific promoter** (`ApoE-hAAT` by default). The designer warns if a ubiquitous
  promoter is chosen for this arm, because expression outside the liver is not a reduced
  effect, it is a different one.
- **miR-142 target sites** in the 3' UTR, which suppress expression in haematopoietic cells
  and so keep the antigen out of the cells that would present it immunogenically. 88 bp of a
  4.7 kb budget.

And one feature that would be actively wrong: miR-122 target sites suppress hepatic
expression, which is this arm's entire mechanism. The designer treats that combination as an
error, not a warning.

## Why the active site has to die

The autoantibody epitopes sit in the catalytic domain, so that is the fragment worth
delivering. But the isolated catalytic domain is an enzyme: it folds on its own and it works
on its own. Expressed constitutively in the liver of a patient who was taking a statin to
suppress exactly that pathway, and with no way to withdraw it once dosed, that is not a
side effect worth managing.

So the designer substitutes alanine at each annotated active-site residue inside the window,
in the emitted sequence. Two consequences follow, and both are in the output:

1. **The numbering has to be right.** The library's annotation decides where the substitution
   lands. An inactivation that misses leaves a live enzyme; one that lands on a structural
   residue instead can cost the epitope its fold. Confirm against the RefSeq record before
   synthesis.
2. **The epitope has to survive it.** Four substitutions in a folded domain can perturb local
   structure. An epitope destroyed is an epitope that cannot be tolerised to, so confirm the
   patient's own autoantibody still binds the dead protein before committing.

The chimeric receptor in the deletion arm is the deliberate exception: its displayed domain
keeps the native sequence, because it is extracellular with nothing to catalyse and it has to
present the surface the antibody binds.

## Whole domain or peptides

`HMGCR-CD-dead` carries the whole catalytic domain, 1,287 bp. `HMGCR-epitope-string` carries
selected class II peptides in about 405 bp, which leaves the entire budget for regulatory
elements.

The difference is not size, it is what each one assumes. The whole domain is processed by the
patient's own antigen-presenting cells into whatever their own class II can hold, so it needs
no HLA type. The concatemer's peptides were selected for presentation by particular alleles,
so it is a bet on restriction, and in a patient carrying neither allele it can be expressed
perfectly and never reach a T cell. The designer therefore refuses the concatemer without a
two-field DRB1 type and clears the whole domain without one.

`HMGCR-CD-Fc` secretes the dead domain as an Fc fusion, which extends half-life and routes it
through Fc receptors. It also puts the antigen into circulation, where this patient's existing
anti-HMGCR IgG will bind it — so in a high-titre patient, expect immune complexes and clear
that risk before preferring it to the non-secreted payload.

## What it cannot do

Tolerance acts on the repertoire. It does not touch existing plasma cells, and circulating IgG
has a half-life of about three weeks, so nothing in this arm lowers titre quickly and nothing
in it protects a fibre this month. In active disease — the designer flags creatine kinase at
or above 10,000 U/L specifically — this arm alone will not reach the patient on any useful
timescale.

That is what the regimens are for. `delete+tolerise` clears the B cells first and then holds
the regenerating repertoire tolerant; `shield+tolerise` protects the fibre now and rewrites
the instruction slowly. Titre is the pharmacodynamic endpoint for this arm, read over months
against a recorded baseline — which is one reason the profile asks for one.
