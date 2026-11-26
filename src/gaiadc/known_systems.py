"""Known systems used for validation. Every ID was checked against the paper text.

Gaia BH1: El-Badry et al. 2023a (arXiv:2209.06833), Sect. 1: "Gaia DR3
    4373465352415301632. We colloquially refer to the source as Gaia BH1."
    nss_solution_type = Orbital (stated in El-Badry et al. 2023b).
Gaia BH2: El-Badry et al. 2023b (arXiv:2302.07880), Sect. 1: "published in
    Gaia DR3 ... with source id 5870569352746779008";
    nss_solution_type = AstroSpectroSB1 (same paper).
"""
KNOWN = {
    "Gaia BH1": {"source_id": 4373465352415301632, "nss_solution_type": "Orbital"},
    "Gaia BH2": {"source_id": 5870569352746779008, "nss_solution_type": "AstroSpectroSB1"},
}
