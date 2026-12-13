"""The three arms, their payloads, defaults and guidance.

The arms are ordered by where they cut into the disease, from the instruction that issues
the attack to the step that carries it out.  Only the first one rewrites anything; the other
two are the ones that work this month.

They are offered as parallel choices and they are not parallel in one respect: the shield
stops when you stop redosing, while liver tolerisation and ex-vivo deletion of the
anti-HMGCR B-cell compartment do not.  Each arm therefore carries `reversible` and
`reversible_note`, and the gate states it with the selection rather than leaving the reader
to infer it from the mechanism.
"""

PROGRAMS = {
    "tolerance": dict(
        name="Tolerance (rewrite the CD4 instruction)",
        payloads=["HMGCR-CD-dead", "HMGCR-CD-Fc", "HMGCR-epitope-string", "HMGCR-CD-active"],
        default="HMGCR-CD-dead", vector="aav",
        promoter="ApoE-hAAT", capsid="AAV8",
        route="in-vivo",
        reversible=False,
        reversible_note="this arm cannot be stopped. A single AAV dose to the liver "
                        "persists as episomal DNA in non-dividing hepatocytes, and the "
                        "change it makes is to the repertoire, which is the point: an "
                        "effect that outlasts the dose cannot be withdrawn if it is "
                        "unwanted. Anti-AAV8 titre also rises after dosing and closes "
                        "re-dosing with the same capsid, so this is one attempt.",
        tip="Expresses the autoantigen in hepatocytes, where presentation is tolerogenic by "
            "default, so the HMGCR-specific helper response is re-educated rather than "
            "suppressed. This is the arm that changes the instruction instead of blocking "
            "its consequences, and the only one whose effect can outlast the dose. It is "
            "also the slowest: it acts on the repertoire, not on the antibody already in "
            "the blood, so on its own it is maintenance therapy and not a treatment for "
            "active weakness."),
    "deletion": dict(
        name="Deletion (delete the B-cell instruction)",
        payloads=["HMGCR-CAAR", "HMGCR-CAAR-28z"],
        default="HMGCR-CAAR", vector="lenti",
        promoter="MND", capsid="VSV-G",
        route="ex-vivo",
        reversible=False,
        reversible_note="this arm cannot be undone. Ex-vivo deletion of the anti-HMGCR "
                        "B-cell compartment removes those cells permanently, and the "
                        "receptor is integrated into a T cell that persists and divides. "
                        "If the specificity turns out to be wrong, or the compartment is "
                        "needed later, there is nothing to stop.",
        tip="A chimeric autoantibody receptor displays HMGCR itself, so the engineered T "
            "cell kills the anti-HMGCR B cells and nothing else: the specificity broad "
            "B-cell depletion gives up. Lentiviral, autologous, ex vivo, so anti-capsid "
            "serology and the packaging limit do not constrain it. Removes the source of "
            "the antibody, not the antibody: circulating IgG persists for weeks after the "
            "last plasma cell is gone, and long-lived plasma cells in marrow niches carry "
            "little surface immunoglobulin for the receptor to find."),
    "shield": dict(
        name="Shield (block the effector step)",
        payloads=["CD59", "CD55", "CD55-CD59"],
        default="CD55-CD59", vector="aav",
        promoter="MHCK7", capsid="AAVrh74",
        route="in-vivo",
        reversible=True,
        reversible_note="this arm stops when you stop. It changes no immune instruction, "
                        "so its effect lasts as long as the regulator is expressed and "
                        "fades when it is not. That is the trade against the other two: "
                        "the reversible arm is also the one that leaves the cause in "
                        "place. Re-dosing is still limited by anti-AAVrh74 titre.",
        tip="Puts a complement regulator on the sarcolemma, so the membrane attack complex "
            "stops forming on the fibres the antibody has marked. It changes no immune "
            "instruction at all and the autoantibody keeps being made; what it buys is the "
            "muscle, while something slower works on the cause. The only arm that does not "
            "need to know which autoantibody the patient has, and so the only one available "
            "in seronegative disease."),
}

# Two-vector regimens the designer can emit in one run.
REGIMENS = {
    "delete+tolerise": dict(
        name="HMGCR-CAAR then HMGCR-CD-dead (recommended)",
        payloads=["HMGCR-CAAR", "HMGCR-CD-dead"],
        tip="Deletion clears the B cells that are making the antibody; tolerance keeps the "
            "repertoire that regenerates afterwards from making it again. The order is the "
            "point and it is sequential, not simultaneous: the receptor needs its target "
            "cells present to find them, and a liver tolerogen expressed first would be "
            "working against the campaign. Expect a gap of weeks after depletion before "
            "antibody titre falls, set by immunoglobulin half-life rather than by either "
            "vector."),
    "shield+tolerise": dict(
        name="CD55-CD59 with HMGCR-CD-dead",
        payloads=["CD55-CD59", "HMGCR-CD-dead"],
        tip="Protects the fibre now and rewrites the instruction slowly, with no B-cell "
            "depletion and no manufacturing campaign. The combination for a patient who "
            "cannot wait out a tolerance timeline but should not be depleted - and the one "
            "that leaves the autoantibody entirely in place, so creatine kinase is the "
            "endpoint to follow, not titre."),
}
