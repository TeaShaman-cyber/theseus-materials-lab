# Phonix YAG 49–51 meV phonon-lifetime audit

Date: 2026-12-06. Source release: Phonix v2026.03.28.1. Material: Y3Al5O12 (YAG), mp-3050. Archive license: CC BY 4.0.

Phonix reference: M. Ohnishi et al., Database and deep-learning scalability of anharmonic phonon properties by automated brute-force first-principles calculations, npj Computational Materials 12, 150 (2026), DOI 10.1038/s41524-026-02033-w.

## Inputs and provenance

| Variant | Source archive | Bytes | SHA-256 |
|---|---|---:|---|
| Unrelaxed | `data_0003001-0004000/mp-3050.tar.gz` | 104398095 | `9ff560314f5539c633043ec761a3169c59c1a20023ec6e627d8c4b8306599e14` |
| Volume relaxed | `data_0003001-0004000/mp-3050-volrelax.tar.gz` | 108861139 | `5a522babcce0ba5a2d0fa923b89e613acf6e4c84781fd48975b0298cedab2845` |

Both hashes match the vendor `SHA256SUMS`; `sha256sum -c` returned `OK` for both. Both archives passed `gzip -t`. Raw archives are retained outside Git under `/home/exedev/workdata/phonix-yag-issue6-20261206/`.

## Method

- Read `kappa/3ph_lasso/{5x5x5,6x6x6,7x7x7}/tau_{300,500}K.csv`, the corresponding `Y3Al5O12.result`, and `Y3Al5O12.self_isotope` directly from each tar archive. No extraction is needed by the audit script.
- Convert frequency using `1 cm^-1 = 0.12398419843320026 meV`; include 49–51 meV only.
- Weight each mode by its irreducible q-point weight from the `#KPOINT` section. These weights already include star multiplicity; the CSV `multiplicity` field is not multiplied again.
- Report weighted medians for the archived lifetime, for rows with `Gamma_iso <= 1e3 cm^-1`, and for the three-phonon linewidth alone. The RTA conversion is `tau_ps = 2.654418729 / Gamma_cm^-1`.
- Flag isotope linewidths above `1e3 cm^-1` as numerical anomalies for audit. This is a screening threshold, not a physical cutoff.

Reproduce from the two raw archives:

```sh
python -B -m experiments.phonix_yag_audit
```

The script intentionally accepts no path arguments. It reads only the two allowlisted archive names from ~/workdata/phonix-yag-issue6-20261206; this avoids an LLM-supplied path becoming a file-read capability. The full compact output, including mesh and temperature breakdowns and archive hashes, is `data/phonix-yag-audit.json`.

## Results: q-point-weighted median lifetime in 49–51 meV

Archived `tau` values include three-phonon and isotope linewidths.

| Variant | Mesh | q-points | 300 K (ps) | 500 K (ps) |
|---|---:|---:|---:|---:|
| Unrelaxed | 5x5x5 | 10 | 1.14847 | 0.63399 |
| Unrelaxed | 6x6x6 | 16 | 1.16589 | 0.64462 |
| Unrelaxed | 7x7x7 | 20 | 1.18885 | 0.65777 |
| Volume relaxed | 5x5x5 | 10 | 1.12676 | 0.62714 |
| Volume relaxed | 6x6x6 | 16 | 1.15129 | 0.63610 |
| Volume relaxed | 7x7x7 | 20 | 1.17995 | 0.65537 |

At 7x7x7:

| Variant | Temperature | All isotope rows (ps) | Excluding flagged isotope rows (ps) | 3ph-only RTA (ps) | Flagged rows |
|---|---:|---:|---:|---:|---:|
| Unrelaxed | 300 K | 1.18885 | 1.19634 | 1.20487 | 15 / 180 |
| Volume relaxed | 300 K | 1.17995 | 1.18533 | 1.20066 | 13 / 175 |
| Unrelaxed | 500 K | 0.65777 | 0.66514 | 0.66684 | 15 / 180 |
| Volume relaxed | 500 K | 0.65537 | 0.66070 | 0.66491 | 13 / 175 |

The flagged rows are confined to irreducible q-points 2 and 20 in the 7x7x7 band. Their isotope linewidths reach 1.12e9 cm^-1 (unrelaxed) and 7.77e8 cm^-1 (volume relaxed), which are not credible as physical linewidths. Their exact cause is unresolved; q-grid / tetrahedron-integration sensitivity is a hypothesis, not a confirmed diagnosis. At 300 K the median shifts by less than 0.7%; at 500 K it shifts by less than 1.2%.

The mesh trend is monotonic across the three available meshes but is not a certified convergence study. No 8x8x8 or denser mesh was present in the archives.

## Gamma-point comparison

At 7x7x7 and 300 K, the unrelaxed calculation has modes at 396.457 cm^-1 with lifetimes 1.358–1.389 ps, and at 399.264 cm^-1 with lifetimes 1.017–1.100 ps. The volume-relaxed calculation has corresponding groups at 395.880 cm^-1 (1.333–1.357 ps) and 398.891 cm^-1 (0.983–1.052 ps).

Polok et al. measured pure YAG by femtosecond Optical Kerr Effect spectroscopy. Their 401.3 cm^-1 Eg mode has a 293 K linewidth of 3.90 ± 0.02 cm^-1 and a fitted coherent-amplitude decay time of 2.72 ps. Since coherent-mode energy is proportional to amplitude squared, the energy-decay comparison is approximately 1.36 ps. This is the same order as the Phonix RTA results. Exact mode symmetry / branch correspondence has not yet been established; this is a spectral-region cross-check, not a strict mode-by-mode validation.

Reference: K. Polok et al., “Coherent optical phonons in pure and Pr3+ doped YAG crystal studied by Optical Kerr Effect spectroscopy”, Chemical Physics 442 (2014) 119–127, DOI `10.1016/j.chemphys.2014.02.015`.

## Use in the finite-bath screen

The 7x7x7 q-weighted medians at 300 K are 1.18885 ps and 1.17995 ps. The screen uses their midpoint, `tau_v = 1.1844 ps`, as a first-order YAG RTA proxy. It is explicitly not a direct measurement of the effective thermal-bath replenishment time `tau_v`.

For the existing illustrative case (`E0=1.24 eV`, `Omega=50 meV`, `T=300 K`, `M=1e8`, `F_eff=1e4`, 99% cavity outcoupling, unit background extraction):

- Mode occupation: `n/nB = 0.61706`.
- Gross cold-bath extraction: `4.37680e-10 W/mode`.
- Net cooling after local optical heat: `3.29146e-10 W/mode`.
- Conditional mode count for 30 W: `9.11449e10`.
- Idealized mode-count floor at the finite-bath ceiling: `3.49029e10`.

These are conditional model outputs, not device predictions. The active ion density, resonant mode density, optical cross-section, radiative rate, spatial overlap, receiver heat rejection, pump electrical efficiency and cavity losses are not calibrated for a Yb:YAG device.

## Limitations and next checks

1. The archives contain `3ph_lasso` only; no four-phonon calculation is present.
2. The RTA approximation replaces the full coupled phonon collision operator by mode lifetimes. It is a useful first-order mode-to-bath proxy, not a direct measurement of `tau_v`.
3. The outlying isotope linewidths require an alternate-smearing and q-mesh audit before any per-mode use.
4. The archives are for undoped YAG, not calibrated Yb:YAG. Dopant-induced scattering and the actual optically selected q/branch remain unknown.
5. The 49–51 meV band median is a screening statistic; a device must identify the specific phonon branch and coupling matrix elements.
6. Phonix documents a 1000x error in the CSV `MFP[nm]` column. This audit does not use that column.

Next research steps: establish branch symmetry / mode character near the 50 meV transition; rerun isotope scattering with alternate smearing and denser q meshes; inspect the full collision operator beyond RTA; then decide whether the YAG RTA lifetime is sufficiently representative to tighten `tau_v` in the finite-bath model.


## External method and data references

- Phonix download, API, archive layout and CC BY 4.0 terms: https://phonix-db.org/download.html and https://phonix-db.org/terms.html
- Phonix v2026.03.28.1 known issue for the 1000x MFP[nm] column: https://phonix-db.org/ver2026.03.28.1/index.html
- ALAMODE ANPHON formalism and RTA lifetime definition: https://alamode-code.github.io/alamode/master/en/anphondir/formalism_anphon.html
- Independent YAG Optical Kerr Effect measurement: https://doi.org/10.1016/j.chemphys.2014.02.015
