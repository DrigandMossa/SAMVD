# Start here

Fifteen minutes, no downloads.

## 1. See the catalogue

    python -m samvd --list

Three arms, nine payloads, two backbones. The `allele_rule` column is the one to read first:
`identity` payloads are antigens and prefer the patient's own sequence; `function` payloads
have to work and prefer the reference. The gate treats them oppositely, on purpose.

## 2. Write the example set

    python -m samvd --example ex
    cat ex/README.txt

Synthetic sequences, generated deterministically, with changes planted where each branch of
the gate will meet them: one inside the catalytic window, one in the membrane region, one in
CD59. They are not real human sequences and must never be used as a reference for a real
design.

## 3. Build the lead vector

    cd ex
    python -m samvd --program tolerance --profile profile_hmgcr.txt \
        --patient hmgcr_patient_window.fasta --reference hmgcr_reference.fasta \
        --classify classifications.tsv --bins bins.tsv --out out1

Read the feature table. The `goi` line says `residues 460-888 of 888`: the construct carries
the catalytic domain, not the gene. There is an `ATG` element in front of it, because a
fragment cut at residue 460 has no start codon of its own and nothing upstream supplies one.

Then read the checks. One says the active site was destroyed and names the substitutions —
translate the CDS in `out1/*.gb` and confirm them. One says the patient's difference inside
the window is carried *because the patient's own allele is being used*, which is the whole
reason the identity rule exists.

## 4. Watch it refuse

    python -m samvd --program tolerance --profile profile_srp.txt --gate
    python -m samvd --program tolerance --payload HMGCR-CD-active --profile profile_hmgcr.txt --gate
    python -m samvd --program tolerance --payload HMGCR-epitope-string --gate

Wrong antigen; a live active site aimed at the liver; a restriction-dependent payload in an
untyped patient. Each refusal names what would have gone wrong and what to do instead.

Then the one that does not refuse:

    python -m samvd --program shield --profile profile_seronegative.txt \
        --payload CD59 --patient cd59_patient.fasta --reference cd59_reference.fasta \
        --classify classifications.tsv --out out4

Seronegative disease has no identified antigen, so tolerance and deletion have no target. The
complement brake does not care which antibody is doing the marking.

## 5. The regimen

    python -m samvd --regimen delete+tolerise --profile profile_hmgcr.txt \
        --patient hmgcr_patient_window.fasta --reference hmgcr_reference.fasta --out out7

Two vectors, two backbones, one run. Note that the detargeting changes between them: miR-142
on the liver cassette, none on the lentiviral one. Carrying one arm's default into the other
would suppress the compartment the arm works in.

## Where to look in the source

- `samvd/parts/immunology.py` — the four instructions, the HLA notes, the thresholds
- `samvd/parts/payloads.py` — the catalogue, and what `allele_rule` and `inactivate` mean
- `samvd/patient/gate.py` — every decision, in the order it is made
- `samvd/design/builder.py` — the window cut and the inactivation
