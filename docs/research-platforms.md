# Research platforms and solver access

**Inventory date:** 2026-12-07
**Scope:** Materials Lab research access, data sources, remote simulation engines and the boundary between exe.dev Cloud Shell and ChatGPT-native MCP connectors.

This document records observed access and capability. A visible catalog entry, successful authentication, or healthy engine is not evidence that a scientific calculation has completed or that its result is physically valid.

## 1. Access surfaces: keep the routes separate

| Platform | Access surface | Configured route | Evidence state |
|---|---|---|---|
| Phonix | Theseus Cloud Shell / exe.dev | Provider-held HTTP proxy `phonix-db` to the Phonix data API | Versioned YAG archives downloaded, vendor checksums and gzip integrity verified. Data source, not a solver. |
| Mat3ra | Theseus Cloud Shell / exe.dev | Provider-held HTTP proxy `mat3ra` to the Mat3ra MCP endpoint | Tool/workflow discovery and Si material readback verified. One QE Total Energy job finished; `total_energy=-258.6295064478344 eV` read back. Input deck and convergence settings remain unverified; smoke test only. |
| AiiDAlab | Theseus Cloud Shell / exe.dev | Provider-held HTTP proxy `aiidalab` to the AiiDAlab JupyterHub API | Personal server authorization and readiness, Python 3 kernel specification, and application-directory readback verified. No AiiDA/QE calculation executed. |
| nanoHUB Rappture | ChatGPT-native MCP | OAuth connector, `https://nanohub.org/api/mcp/rappturemcp/mcp` | Connected. Live build and 428-entry catalog verified; relevant tool metadata and input schemas inspected. PhotonicsTK dry-run preflight failed; no numerical solver result yet. |
| nanoHUB PADRE | ChatGPT-native MCP | OAuth connector, `https://nanohub.org/api/mcp/padremcp/mcp` | Connected. PADRE engine health check ready; six device classes discovered. No device simulation run yet. |

**Routing rule:** exe.dev provider proxies belong in `theseus-cloud-shell`. The nanoHUB Rappture and PADRE OAuth connections are ChatGPT MCP connectors; they are not Cloud Shell integrations and their credentials must not be copied into the VM or this repository. AiiDAlab, Mat3ra and Phonix are currently reached through the governed Cloud Shell route.

The exact proxy configuration, secret handling and guest-side commands remain canonical in [Theseus Cloud Shell provider documentation](https://github.com/TeaShaman-cyber/theseus-cloud-shell/blob/main/providers/exe-dev/README.md). Do not duplicate tokens, account IDs or other credentials here.

## 2. Cloud Shell / exe.dev services

### 2.1 Phonix — first-principles phonon data

- Guest integration: `phonix-db`; upstream: [phonix-db.org](https://phonix-db.org/).
- Authentication is injected by the provider proxy as an HTTP Bearer header. The API key remains in the provider-held integration; it is not stored in Git or chat.
- Phonix is a versioned data source, not a remote simulation engine.
- The YAG reference uses release `v2026.03.28.1`, material `Y3Al5O12` (Materials Project `mp-3050`), under CC BY 4.0.
- The two source archives were checked against the vendor SHA256SUMS and passed gzip integrity checks. The audit script reads only allowlisted archive names from the research artifact directory; raw archives are intentionally not committed.
- The 49–51 meV, 300 K, 7×7×7 q-weighted RTA median is 1.18885 ps (unrelaxed) and 1.17995 ps (volume-relaxed); the model uses their midpoint, 1.1844 ps, only as a first-order mode-to-bath proxy. It is not a direct measurement of the effective thermal-bath replenishment time.
- The archive contains three-phonon LASSO data; no four-phonon result is present. The documented 1000× error in the CSV MFP[nm] column is not used.

Research evidence: [YAG phonon-lifetime audit](../data/phonix-yag-audit.md), [compact machine-readable audit](../data/phonix-yag-audit.json), [Materials Lab issue #6](https://github.com/TeaShaman-cyber/theseus-materials-lab/issues/6).

### 2.2 Mat3ra — remote materials workflows

- Guest integration: `mat3ra`; provider proxy exposes the Mat3ra MCP endpoint inside the governed VM. Authentication uses provider-injected `X-Account-Id` and `X-Auth-Token` headers.
- Platform documentation: [Mat3ra MCP overview](https://docs.mat3ra.com/mcp-server/overview/), [API token preferences](https://docs.mat3ra.com/accounts/ui/preferences/api/), [community compute conditions](https://docs.mat3ra.com/other/community-programs/).
- Verified discovery includes tools/workflows and a Silicon `mp-149` material readback.
- One Quantum ESPRESSO Total Energy reference job was created and submitted with the documented individual/free-route constraints: cluster-101, queue D, one node and one processor. Job ID `LocAA6ziPRA7GEujo` now reads `status=finished`, `errors=null`; `get_property(total_energy)` returned `-258.6295064478344 eV`. This confirms result retrieval only. The full input deck, pseudopotential, plane-wave cutoff, k-mesh and convergence evidence have not been read back, so treat this as a solver/transport smoke test, not a validated silicon reference. Do not blindly resubmit.
- Free-route limits recorded from the provider documentation: cluster-101 and queue D, one node per job, up to 10 queued jobs and a default 10 GB disk. Queue/core/time policy still applies. No paid queue is authorized by this inventory.
- Mat3ra's job status, results, account entitlement and billing state are separate facts. A successful submit response does not establish a completed calculation or a zero-cost result.

Operational setup and the exact job receipt: [Cloud Shell issue #88](https://github.com/TeaShaman-cyber/theseus-cloud-shell/issues/88), [Materials Lab issue #17](https://github.com/TeaShaman-cyber/theseus-materials-lab/issues/17).

### 2.3 AiiDAlab — JupyterHub-hosted scientific environment

- Guest integration: `aiidalab`; upstream: [AiiDAlab demo](https://demo.aiidalab.io/), backed by JupyterHub.
- The personal API token is created in the authenticated JupyterHub account. The provider proxy sends a single custom header in the form `Authorization: token YOUR_TOKEN`; it is not a Bearer token.
- Verified read-only checks: `/hub/api/user` returned the owner's personal server and ready state; the server's `/api/kernelspecs` exposed Python 3; `/api/contents/apps` listed the `quantum-espresso` app directory.
- These checks prove authenticated JupyterHub access and application-directory visibility only. They do not prove that Quantum ESPRESSO is executable, that an AiiDA profile is configured, or that a calculation can be submitted and completed. No kernel was created or executed during the connection check.
- The public demo is a temporary environment and may reset. Do not use it as canonical storage; preserve source, inputs, manifests and accepted compact evidence in the project repository.

See [Cloud Shell AiiDAlab API instructions](https://github.com/TeaShaman-cyber/theseus-cloud-shell/blob/main/providers/exe-dev/README.md#aiidalab-personal-jupyterhub-api-2026-12-07).

## 3. ChatGPT-native nanoHUB MCP connectors

These are connected directly to ChatGPT through OAuth. They are separate from the exe.dev VM and do not require copying OAuth tokens into Cloud Shell.

### 3.1 Rappture catalog and discovered candidates

Live build information returned:

- App: `rappturemcp`, version `0.1.0`.
- Source SHA-256: `2257177be6cbc05b6fdeb01fac450ec81c89582e9c9e1218498b2e2b2e71f9c2`.
- Catalog size: 428 entries.
- Tool metadata reports several classic Rappture apps as available. Their adaptive Rappture 2 UI is not available; classic tool inputs can still be inspected and opened through the MCP App route.

The following candidates were found by live catalog search and, where noted, their input metadata was inspected. **Available in the catalog is not the same as solver benchmarked.**

| Tool | Catalog description / likely role | Observed input scope and limitation |
|---|---|---|
| `photonicsdb` | Nanophotonics material database: optical constants | Available metadata found. Input schema and numerical data not yet audited. |
| `photonicsrt` | Nanophotonics material database: reflectance and transmittance | Transfer-matrix solver for plane-wave reflection/transmission through planar multilayer stacks at arbitrary incidence. Best-matched first alternative for the analytic Fresnel benchmark; runtime not yet verified. See [Purdue project inventory](https://engineering.purdue.edu/~shalaev/projects.php) and [nanoHUB resource](https://nanohub.org/resources/photonicsrt). |
| `photonicstk` | Molecular Foundry Photonics Toolkit; Meep-based photonics workflow | Input metadata exposes input-file generation, dry-run, full simulation and post-processing; 3D geometry, resolution, material presets and PML controls. A custom dielectric option exists. Four 2026-12-07 dry-run preflights produced no numerical result; the latest attempts fail because `meep1` is missing from the backend. No YAG preset or validated 24.8 μm result has been established. |
| `acmenpds` | Active Media FDTD Nanophotonic Device Simulator | Input metadata exposes FDTD grid spacing, simulation time, waveguides, TE/TM polarization and optical wavelengths (defaults include 1250/1550 nm). Our 50 meV reference is about 24.8 μm; support and accuracy in that band must be established before use. |
| `nwldos` | Coaxial nanowire optical properties, LDOS and Purcell factor | Input metadata exposes wavelength and core/shell geometry/material choices; the inspected wavelength range defaults to 300–1000 nm. Not a direct match to the 24.8 μm reference. |
| `phononlifetime` | Spectral phonon relaxation time from normal-mode analysis using molecular dynamics | Built-in material choices include graphene, graphite, CNT, diamond, Si, Ge, SiC and Ar; YAG is not a preset. Custom basis and LAMMPS potential fields exist, but no validated YAG potential is supplied by this discovery. |
| `spectralnemd` | Spectral phonon temperature and heat flux from NEMD | Material choices include graphene, Si and a cubic-material path; custom basis and interatomic-potential inputs exist. Potentially extensible to YAG only after selecting and validating a suitable potential. |
| `1dphononbte` | One-dimensional phonon Boltzmann transport solver | Modes are a constant-temperature boundary condition or a simplified silicon-on-insulator hotspot. This is a reduced 1D model, not an arbitrary YAG device solver. |
| `mcpt` | Monte Carlo phonon transport simulator | Inspected material selector currently offers Si. Use as a silicon-method reference, not as YAG evidence. |
| `thermalcond` | Thermal conductivity calculator | Inspected material selector currently offers Silicon only. |
| `nmstthermal` | nanoMaterials nanoscale thermal transport | Catalog metadata available; detailed input contract and numerical behavior not yet inspected. |
| `ddsolarcell` | 1D drift-diffusion model for crystalline solar cells | Input metadata includes SRH, Auger and radiative-recombination parameters. Useful for semiconductor/recombination analogies, not a CPU cooler model. |
| `solarte` | Solar thermoelectric power-generation simulator | Inputs include absorber emissivity/absorptance, optical transmittance, thermal-transfer coefficients and thermoelectric material data. Useful as a comparison model for coupled optical/thermal conversion, not direct proof of heat-to-photon cooling. |

Relevant upstream entry points: [nanoHUB developer API](https://nanohub.org/developer/api), [Molecular Foundry PhotonicsTK](https://nanohub.org/resources/photonicstk), [nanoHUB remote client](https://github.com/denphi/nanohub-remote).

### 3.2 PADRE semiconductor TCAD

- Direct ChatGPT MCP connector: `https://nanohub.org/api/mcp/padremcp/mcp`, OAuth.
- Live health check returned `ready=true`; engine library `nanohubpadre 0.0.11`.
- Six device classes were discovered: PN diode, MOS capacitor, MOSFET, MESFET, BJT and Schottky diode.
- Available action groups cover I–V and C–V curves, band diagrams, carrier concentration, electrostatic potential/field, input-deck inspection, run logs and output-file inspection.
- PADRE is a semiconductor device TCAD route. It does not by itself solve the optical extraction or phonon-relaxation problem.
- The health check validates engine import/readiness and writable cache only. No device was created or simulated during connector acceptance.

### PhotonicsTK runtime preflight (2026-12-07)

Four dry-run records were inspected. The first failed on an unsupported `end` constructor argument; the second used an invalid zero-width source frequency band. The last two generated Meep input but returned `/bin/bash: meep1: command not found`; subsequent missing-HDF5-path errors are downstream because the solver did not create its result directory. The run-history API's `status=success` means the record was retrievable, not that the solver succeeded. No R/T/field data were produced. Do not retry PhotonicsTK until the backend executable is staged. Public tool record: [PhotonicsTK DOI](https://doi.org/10.4231/D34B2X47X) (selected version reported unpublished/not runnable; archive v1.02).

PhotonicsRT is the preferred first fallback for the planar-interface benchmark because its documented transfer-matrix method directly computes reflectance and transmittance for multilayer stacks. First test the lossless normal-incidence interface `n1=1, n2=2` against `R=1/9, T=8/9, A=0`; only then add layers, angle and polarization.

## 4. How solver evidence enters the Materials Lab

The project now has external numerical engines, but its accepted conclusions must still come from reproducible, benchmarked evidence.

Use this evidence ladder:

1. **Analytical reference:** derive the expected limiting case independently (for example, Fresnel coefficients, energy conservation or a known transport limit).
2. **Solver preflight:** inspect the exact tool, input schema, supported material, units, boundary conditions, discretization and output definitions.
3. **Executed solver run:** record the exact input deck, solver/tool version, run ID, logs, status and output hashes. A submit response or a ready health check is not a completed run.
4. **Numerical verification:** compare against the analytical reference or a published benchmark; check energy balance and convergence under mesh/time-step refinement.
5. **Independent cross-check:** compare a second solver or independent experimental dataset where possible. Explain differences in assumptions and physics.
6. **Coupled system ledger:** transfer only verified parameters into the Materials Lab's signed heat/energy model. Preserve optical extraction, parasitic absorption, carrier transfer, phonon replenishment, receiver rejection, pump input and entropy terms without double counting.

### First bounded benchmarks

- **Optical solver:** use `photonicstk` or `photonicsrt` for a simple lossless planar interface. Compare against normal-incidence Fresnel values for \(n_1=1\), \(n_2=2\): \(R=1/9\), \(T=8/9\), \(A=0\), and \(R+T+A=1\). Refine the spatial resolution and confirm convergence before moving to multilayers, photon recycling or a cavity. Inspect the exact app inputs and output definitions first.
- **Phonon solver:** use silicon-only tools (`thermalcond`, `mcpt`, or the silicon path in `1dphononbte`) only as method/transport smoke tests. For YAG, first identify a validated interatomic potential and structure. `spectralnemd`'s cubic-material/custom-potential path is a candidate, not an already validated YAG route.
- **Material parameters:** retain Phonix as the current YAG anharmonic-phonon data source; investigate the flagged isotope linewidths, q-mesh sensitivity, mode symmetry and RTA-versus-collision-operator limitations before treating its median as the effective bath-replenishment time.
- **Carrier/device model:** use PADRE only for a clearly specified semiconductor subproblem (junction, contact, carrier profile or device I–V/C–V). It is not a substitute for the optical or phonon solver.
- **Whole-system conclusion:** no FDTD, BTE, MD, DFT or TCAD output alone demonstrates net processor cooling. The coupled model must show positive useful heat lift after pump power, optical/non-radiative losses, backflow and receiver heat rejection, with consistent energy and entropy balances.

### Run record required for accepted evidence

For every nontrivial external run, preserve:

- provider and access surface (Cloud Shell proxy or ChatGPT MCP);
- exact tool name, version/build and source revision when exposed;
- material identity, structure source, potential/force-field provenance and license;
- complete inputs with units, boundary conditions, geometry and initial state;
- mesh, timestep, convergence/refinement settings and tolerances;
- run/job ID, terminal status, solver log and resource/quota consumption;
- output artifact names, byte counts and SHA-256 hashes;
- analytical/published benchmark, energy-balance residual and independent cross-check;
- limitations, unmodeled channels and the exact claim the result supports.

Keep credentials out of Git and chat. Keep large raw outputs outside Git unless there is a specific archival decision; commit compact provenance, manifests and small derived data. Do not use a public demo environment as canonical storage.

## 5. Runtime map

~~~mermaid
flowchart TD
  subgraph CS["Theseus Cloud Shell / exe.dev"]
    P["Phonix: versioned phonon data"]
    M["Mat3ra: remote materials workflows"]
    A["AiiDAlab: JupyterHub / AiiDA environment"]
  end
  subgraph MCP["ChatGPT-native MCP"]
    R["nanoHUB Rappture: photonics / phonon / thermal tools"]
    D["nanoHUB PADRE: semiconductor TCAD"]
  end
  subgraph LAB["Theseus Materials Lab"]
    S["Analytical models and signed energy ledger"]
    V["Benchmarks, convergence and cross-checks"]
    E["Versioned manifests and accepted evidence"]
  end
  P --> S
  M --> V
  A --> V
  R --> V
  D --> V
  S --> V --> E
~~~

## 6. Current disposition

- Connected and runtime-checked: Phonix proxy, Mat3ra proxy, AiiDAlab proxy, nanoHUB Rappture MCP and nanoHUB PADRE MCP.
- Dataset-backed YAG audit: committed in this repository; see `data/phonix-yag-audit.md`.
- Mat3ra: the reference QE job finished and `total_energy` was read back; input/convergence details remain unavailable, so it is a smoke test only.
- AiiDAlab: JupyterHub and application directory access verified; no QE/AiiDA job executed.
- nanoHUB: no numerical simulation has been accepted. PhotonicsTK dry-run preflight is blocked by missing `meep1`; PhotonicsRT is the preferred transfer-matrix route for the first Fresnel benchmark. PADRE health check only.
- **No external solver result has yet been accepted as a validated prediction of net cooling.** The next step is a small analytical benchmark in the optical solver, followed by a material-appropriate thermal calculation.
