"""Published facts the analysis uses, with their sources.

Nothing here came from a Gaia outcome table. Periods in this file never
reach a solver; they only score recovery after the blind fits exist.
Inclination conventions stay verbatim in the comments, since a silent
90-degree error is exactly how an alignment claim goes wrong.
"""

# Spectroscopic benchmark periods. LoTr 1 has none: Tyndall et al. (2013)
# expected 1-3 years, Bond et al. repeated in 2024 that it is unknown, and
# the 11.28-year photometric modulation was published as a magnetic cycle.
BENCHMARKS = {
    "LoTr 5": dict(period=2689.0, error=52.0, eccentricity=0.249, k=4.630,
                   ref="Aller et al. 2018, arXiv:1801.06032; Jones et al. 2017, arXiv:1703.05096"),
    "MPA J1508-6455": dict(period=2024.0, error=22.0, eccentricity=0.38, k=17.5,
                           k_cool=8.1,
                           ref="Mousley et al. 2026, arXiv:2611.23019"),
    "LoTr 1": dict(period=None,
                   ref="Tyndall et al. 2013, arXiv:1309.4307; no measured orbital period"),
}

# Nebula symmetry axis: theta is the acute angle to the line of sight in
# every paper below, so alignment predicts folded orbital i = theta with no
# complement. pa_axis is the projected polar axis, modulo 180 degrees.
NEBULAE = {
    "WeBo 1": dict(theta=(69.0, 78.0), pa_axis=83.0, in_test=True,
                   note="Smith et al. 2007: axis inclined by 75+-3 deg to the line of "
                        "sight; Bond et al. 2003 deprojection gives 69 deg. Slits in "
                        "Tyndall et al. 2013 put the polar axis near 83 deg."),
    "LoTr 5": dict(theta=(17.0, 17.0), pa_axis=55.0, in_test=True,
                   note="Graham et al. 2004 XSHAPE: polar axis at PA 55 deg, inclined "
                        "17 deg to the line of sight, no uncertainty, not unique. Jones "
                        "et al. 2017 showed 17 deg forces a super-Chandrasekhar companion."),
    "MPA J1508-6455": dict(theta=(85.0, 90.0), pa_axis=33.0, in_test=True,
                           note="Mousley et al. 2026 SHAPE cylinder at 85-90 deg, where "
                                "90 deg is edge-on by their own mass argument. UVES slits "
                                "at 123 and 33 deg followed major and minor axes."),
    "NGC 3132": dict(theta=(15.0, 45.0), pa_axis=60.0, in_test=False,
                     note="Kastner et al. 2024 SMA: symmetry axis 15-45 deg to the line "
                          "of sight for the main ring, minor axis at 60 deg. De Marco "
                          "et al. 2022 give about 30 deg. The DR4 orbit circles the "
                          "wide A star, not the ionizing star, so it stays out of the "
                          "alignment test and serves as a bystander comparison."),
    "LoTr 1": dict(theta=None, pa_axis=None, in_test=False,
                   note="Tyndall et al. 2013 decline to quote an inclination; the outer "
                        "shell is almost circular, so near pole-on is qualitative only."),
}

# Identity of the moving Gaia source, primary mass range for the mass
# arithmetic, and prior status. m1 is the star that owns most of the G light
# where that is known, because the photocentre formula needs a reference.
IDENTITY = {
    "WeBo 1": dict(kind="unresolved blend, cool giant owns the optical light",
                   m1=(1.0, 1.5), prior="known binary, new period",
                   note="K0 III:p Ba5 giant plus a hot star seen only in the ultraviolet "
                        "(Bond et al. 2003; Siegel et al. 2012). The 4.7 d signal is "
                        "spot rotation. No radial-velocity study exists."),
    "LoTr 1": dict(kind="unresolved blend, cool giant owns the optical light",
                   m1=(1.0, 1.5), prior="known binary, new period",
                   note="K1 III giant plus a DAO white dwarf above 100 kK (Tyndall et "
                        "al. 2013). No barium enhancement. The 6.4 d signal is rotation."),
    "LoTr 5": dict(kind="unresolved blend, cool giant owns the optical light",
                   m1=(0.9, 1.3), prior="known binary, known period",
                   note="Rapidly rotating G giant plus a hot ionizing star. Spectroscopy "
                        "covered two cycles (Aller et al. 2018)."),
    "Pa 27": dict(kind="unresolved blend, cool giant owns the optical light",
                  m1=(1.0, 1.5), prior="known binary, new period",
                  note="K0 III giant with a roughly 50 kK companion from a GALEX excess "
                       "(Bond & Zeimann 2024). DR3 already showed a 47.5 km/s velocity "
                       "range, so motion was known and the period wasn't."),
    "MPA J1508-6455": dict(kind="unresolved blend, both stars contribute",
                           m1=(0.48, 0.64), prior="known binary, known period",
                           note="sdO at 46,600 K plus a K giant supplying about half the "
                                "RVS-window flux (Mousley et al. 2026). m1 is the sdO's "
                                "Kiel mass, so the flux ratio matters enormously here."),
    "NGC 3132": dict(kind="resolved companion, the bright A star HD 87892",
                     m1=(2.25, 2.55), prior="known wide binary, new inner period",
                     note="The catalogue entry is HD 87892, an A2V star of 2.40+-0.15 "
                          "solar masses 1.7 arcsec from the ionizing white dwarf "
                          "(De Marco et al. 2022; Sahai et al. 2023). A 992 d orbit "
                          "here is a third body around the A star. It can't be the "
                          "25,500-year wide pair and it can't shape the nebula."),
    "Hen 2-187": dict(kind="probable ionizing star",
                      m1=(0.53, 0.66), prior="no prior binary evidence found",
                      note="O(H)7-9 ((f)) spectrum, no companion search, no velocities "
                           "(Weidmann et al. 2020). The Zanstra temperature contradicts "
                           "the spectral type and isn't used."),
    "M 3-4": dict(kind="unresolved blend or reddened ionizing star",
                  m1=(0.53, 0.66), prior="no prior binary evidence found",
                  note="Continuous spectrum in Weidmann et al., highly excited bipolar "
                       "double shell (Sabin et al. 2016). The red Gaia colour may be "
                       "nebular light in RP rather than a cool star."),
    "PHRJ0755-3346": dict(kind="unresolved blend, association doubtful",
                          m1=(1.0, 1.5), prior="no prior binary evidence found",
                          note="A 20.1 d irradiated-binary announcement never reached a "
                               "refereed paper, and Zijlstra's review omitted it because "
                               "the star may not belong to the nebula."),
    "Fr 2-2": dict(kind="resolved bright A star, nebula status unsettled",
                   m1=(1.8, 2.2), prior="no prior binary evidence found",
                   note="HD 16686, an A0 star that can't ionize a planetary nebula "
                        "alone. Frew et al. 2006 listed the nebula type as unknown."),
    "Fr 2-15": dict(kind="probable ionizing star, nebula status unsettled",
                    m1=(0.53, 0.66), prior="no prior binary evidence found",
                    note="Frew et al. 2006 listed it as HII?, and the central-star "
                         "choice is disputed in unrefereed imaging. An unrefereed "
                         "DR4 anomaly list (AS-026, 7 Dec 2026, corrected 9 Dec) "
                         "already named this source and its catalogue period."),
    "FP J1912-0331": dict(kind="probable ionizing star, very nearby",
                          m1=(0.53, 0.66), prior="no prior binary evidence found",
                          note="Intensely blue central star of a possible nebula. The "
                               "8 mas parallax puts it near 125 pc, where a 17 d "
                               "astrometric orbit is a white-dwarf binary claim that "
                               "needs velocities, not another resampling."),
    "SuWt 2": dict(kind="field binary, not the central star",
                   m1=(5.4, 5.4), prior="known binary, known period",
                   note="NSV 19992 is two A1 V stars in a 4.9 d eclipsing orbit. Jones "
                        "& Boffin 2017 showed its systemic velocity doesn't match the "
                        "nebula, so the real central star is still unidentified. The "
                        "poorly constrained outer solution describes a field system."),
    "Me 1-1": dict(kind="unresolved blend, cool giant owns the optical light",
                   m1=(1.0, 1.5), prior="known composite, new period",
                   note="K bright giant sitting off the nebula centre, probably a yellow "
                        "symbiotic system (Pereira et al. 2008)."),
    "Hen 3-1312": dict(kind="unresolved blend, F supergiant spectrum",
                       m1=(1.0, 1.5), prior="known composite, new period",
                       note="F(6-7) I spectrum with emission lines that need a hot source "
                            "(Pereira 2004). Binarity was an inference, not a detection."),
}

ACCELERATION_NOTES = {
    "Lo 8": "O(H)3 Vz central star with no binary claim. The acceleration is the "
            "strongest in the sample and the source is uncrowded.",
    "Sh 2-216": "DAO white dwarf at 95 kK in the nearest large nebula. TESS found no "
                "significant variability, and our raw fit is weak.",
    "We 1-6": "O(H)-type central star, no binary claim, weak raw fit.",
    "K 1-6": "No longer a planetary nebula: Merc et al. 2026 show interstellar gas "
             "ionized by a hot white dwarf in a hierarchical triple. The 21.3 d "
             "signal is spots on the K dwarf.",
    "Pa 161": "Composite energy distribution and contested status.",
    "BRAN 229": "Cool-companion evidence was reported but never published; the "
                "association itself is unclear.",
    "StDr Objet 2": "Possible nebula with no central-star literature at all.",
}

# An unrefereed Skydex survey posted 15 Dec 2026 ran a similar Gaia DR4
# epoch-photometry search over Chornay & Walton central stars. It's a dated
# public claim, so priority for these periods isn't ours even though our
# registration and solvers never saw it. Five were claimed there as close
# binaries; thirteen sat in attached Gaia-only or follow-up tables,
# explicitly not claimed. No peer-reviewed paper before December gives any
# of the 25 nominations a photometric period.
SKYDEX_CLAIMED = {"PHR J1007-5304", "Hen 2-112", "PTB 31", "Pa 50", "SaSt 3-166"}
SKYDEX_UNCLAIMED = {"Wray 17-59", "MPA J1240-5347", "PTB 19", "MPA J0913-5445",
                    "Hen 2-262", "SuWt 3", "M 2-42", "Terz N 7", "M 1-22",
                    "M 1-23", "Mul 13", "Th 4-10", "NGC 6439"}
