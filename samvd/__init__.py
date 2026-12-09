"""Vector designer for statin-associated autoimmune myopathy.

Anti-HMGCR immune-mediated necrotizing myopathy is one disease carrying four separable
instructions, and samvd builds vectors against three of them:

    tolerance   Express the patient's own HMGCR catalytic domain, active site destroyed, in
                hepatocytes, where presentation is tolerogenic. Rewrites the HLA class II
                restricted helper instruction rather than suppressing its consequences, and
                is the only arm whose effect can outlast the dose.
    deletion    A chimeric autoantibody receptor displaying HMGCR itself, so an ex vivo
                T-cell product kills the anti-HMGCR B cells and leaves the rest of the
                repertoire intact.
    shield      A complement regulator on the sarcolemma, so the membrane attack complex
                stops forming on the fibres the antibody has marked. Changes no instruction,
                needs no serology, and is the only arm available in seronegative disease.

The eligibility gate is the point of the tool.  Before any cassette is laid out it asks
whether the arm is aimed at something this patient actually has - the serology names the
antigen, the statin has been withdrawn, the biopsy shows the effector step, the construct's
window contains the epitope this patient's antibody binds - and then which allele belongs
in the payload, under two opposite rules.  An antigen payload prefers the patient's own
sequence, because a private epitope the reference lacks is an instruction left standing.  A
functional payload takes the reference unless the patient's variant is cleared, because an
unproven variant in a protein that has to work is a risk with no upside.

Built on the CVD lineage: the parts catalogue, builder and exports are CVD's, the
patient-sequence gate is PVD's, and both backbones are carried because the arms need
different ones.  Standard library only (Python 3.8+).

Research design tool.  Library elements use typical lengths and are written as runs of N
until verified sequences are supplied.  Residue numbers, epitope windows and HLA
associations are library defaults to confirm, not findings about any patient.  Producing
virus requires institutional biosafety approval; a clinical product requires GMP
manufacturing, preclinical safety data and regulatory authorization.  Nothing here is a
clinical protocol or a treatment recommendation.

    python -m samvd                     open the graphical window
    python -m samvd --wizard            answer text prompts instead
    python -m samvd --list              show arms, payloads and parts
    python -m samvd --example DIR       write a runnable example patient set
    python -m samvd --gate ...          run the eligibility gate only, build nothing
    python -m samvd --program tolerance --profile pt.txt --patient pt.fasta \
                    --reference ref.fasta

See README.md for the full option reference.
"""

from .version import __version__

__all__ = ["__version__"]
