# AGEL Survey Tools

A collection of Python pipelines for processing and analysing data from the
[AGEL](https://agel.readthedocs.io) (the ARC Gravitational-arc Eye Legacysurvey) gravitational-lens catalogue.
Three independent packages are included; each has its own environment and README.

---

## Packages

### 1. `agel_xmatch/` — Archive Cross-Match Pipeline

A command-line tool that cross-matches the AGEL lens catalogue against major
astronomical archives, downloads matched data products, and generates postage
stamp images.

**Key features:**
- Cross-matches against JWST (MAST), Chandra, XRISM, XMM-Newton, eROSITA, and
  Swift (HEASARC) in a single run
- Smart JWST filter selection — scores observations by calibration level,
  instrument priority, and wavelength spread to pick the best 1–3 filters per
  source for false-colour imaging
- Parallel FITS downloads for JWST; shell-script generation for X-ray archives
- Postage stamp generation (grayscale, 2-colour, or RGB) with WCS scale bar and
  redshift annotation; per-source FOV and stretch overrides
- Modular stage flags (`--skip-crossmatch`, `--skip-filter`, `--skip-download`,
  `--only-stamps`, `--clean`) so any stage can be re-run in isolation

**Entry point:** `agel_xmatch/archive_pipeline.py`

**Quick start:**
```bash
cd agel_xmatch
conda env create -f environment.yml && conda activate archive-pipeline
python archive_pipeline.py --archive jwst
python archive_pipeline.py --archive jwst chandra xmm
```

See [agel_xmatch/README.md](agel_xmatch/README.md) for the full configuration
reference, pipeline stage diagram, and output directory layout.

---

### 2. `hst_pipeline/` — HST Reduction & Products Pipeline

Takes raw HST FLC/FLT exposures through screening, drizzling, cross-filter
alignment, lenstronomy-ready cutouts and postage stamps. Run per target or as a
resumable batch, from the command line or a small GUI. Your paths and proposals
live in a `pipeline_settings.yaml` in your data directory, not in the repo.

**Key features:**
- Screens exposures (bad exposure time/flags, guiding, streaks, scattered light),
  then drizzles all proposals of a filter together (IR 0.08″/pix, UV 0.05″/pix)
- Cosmic-ray handling chosen by the number of exposures per filter (IR and UV/optical
  paths; L.A.Cosmic for sparse UV data); bright arc cores are protected
- Aligns the filters of a target to a reference filter (coarse then matched-source)
- AGEL-named L1/L2/L3 products, UV mosaics on the IR grid, synthetic green channel,
  HDF5 + FITS cutouts, and grayscale / 2-colour / RGB postage stamps
- Per-target `pipeline_config.yaml` (inputs) and `README.md` (outputs), plus an
  `agel-data-compliance` file-name check

**Entry points:**
| Script | Role |
|---|---|
| `hst_pipeline/batch_runner.py` | Recommended: resumable batch over a proposal's targets |
| `hst_pipeline/hst_gui.py` | Optional GUI: tracker, stamp tuner, per-target parameters |
| `hst_pipeline/hst_reduction.py` | Download → screen → drizzle → align → green image |
| `hst_pipeline/hst_products.py` | Cutouts → offset fitting → postage stamps |

**Quick start:**
```bash
cd hst_pipeline
conda env create -f environment.yml && conda activate hst-pipeline
cp pipeline_settings.example.yaml /path/to/data/pipeline_settings.yaml   # edit paths + proposals
export AGEL_HST_SETTINGS=/path/to/data/pipeline_settings.yaml
python selftest.py                       # sanity check
python batch_runner.py --proposal <PID> --seed
python hst_gui.py                        # optional
```

See [hst_pipeline/README.md](hst_pipeline/README.md) for setup, settings
(`CONFIG_README.md` lists every option), input file formats and adding a proposal.

---

### 3. `kcwi_lensfit/` — KCWI/KCRM IFU Redshift & Kinematics Pipeline

A GUI- and command-line-driven pipeline (`kcwilensfit`) that takes reduced
Keck/KCWI (blue) and KCRM (red) integral-field cubes of a lens system and
produces redshifts for the deflector and every lensed source image, plus the
deflector's stellar velocity dispersion. Compound lenses (several deflectors
and/or source planes) are supported.

**Key features:**
- Tabbed Tkinter GUI (Data → Instrument → Noise & sky → Apertures → Extraction →
  Redshift & kinematics → Output) with every setting pre-filled and documented,
  or a headless run driven by the same JSON config
- Blue and/or red cubes (either arm is optional); blue/red spatial registration
  from the header WCS (default), identity, cross-correlation, or manual offsets
- Apertures from DS9 region files (pixel or fk5/icrs WCS), auto-detection, or
  click-to-place; spectral deblending of lens and arc light, or plain aperture sums
- Measured (not assumed) noise, including the covariance from resampled slicer
  data; sky-line, telluric and light-pollution masking
- Redshift scans with pPXF continuum fits (deflectors) and matched-filter
  emission/absorption line searches (sources), bootstrap errors, and a
  lensing-geometry consistency check across the redshift "ladder"
- Images of the same source can be inverse-variance combined; individual fits can
  be cleared before saving, and **Clear all (new target)** resets the session
- Outputs: `redshifts.csv`, `results.json`, `spectra.fits` / ASCII spectra,
  diagnostic figures, `report.md`, and `config_used.json` for exact re-runs

**Entry point:** `kcwilensfit` (installed console command; `kcwi_lensfit/kcwilensfit/`)

**Quick start:**
```bash
cd kcwi_lensfit
conda env create -f environment.yml && conda activate kcwilensfit
kcwilensfit demo --run        # synthetic compound lens: checks the install end to end
kcwilensfit gui               # open the GUI (optionally: kcwilensfit gui my_config.json)
kcwilensfit run my_config.json
```

See [kcwi_lensfit/README.md](kcwi_lensfit/README.md) for the GUI walk-through,
settings reference (`docs/config_reference.md`), and the science notes.

---

## Repository layout

```
AGEL_survey/
├── agel_xmatch/
│   ├── archive_pipeline.py   # single-script archive cross-match + stamp pipeline
│   ├── environment.yml
│   └── requirements.txt
├── hst_pipeline/
│   ├── batch_runner.py       # resumable batch driver (recommended entry point)
│   ├── hst_reduction.py      # download, screen, drizzle, align, green channel
│   ├── hst_products.py       # cutouts, offset fitting, postage stamps
│   ├── hst_gui.py            # optional GUI (+ gui_backend.py, gui_widgets.py)
│   ├── config.py, layout.py, pipeline_qc.py, target_config.py, target_log.py, ...
│   ├── selftest.py           # synthetic checks: run after any code change
│   ├── pipeline_settings.example.yaml, postage_stamp_config.example.csv,
│   │   batch_processing_tracker.example.csv, targets_template.csv
│   ├── CONFIG_README.md      # every setting explained
│   ├── environment.yml
│   └── requirements.txt
└── kcwi_lensfit/
    ├── kcwilensfit/          # package: pipeline, fitting, plotting, GUI (gui/)
    ├── docs/                 # config_reference.md, science_notes.md
    ├── examples/             # example_config.json, DS9 region file
    ├── tests/                # pytest suite (incl. synthetic compound-lens recovery)
    ├── pyproject.toml
    ├── environment.yml
    └── requirements.txt
```

---

## Requirements

All packages require **Python ≥ 3.9** and conda (recommended). The three
environments are independent — install them separately.

| Package | Core extra dependencies |
|---|---|
| `agel_xmatch` | `astropy`, `astroquery`, `reproject` |
| `hst_pipeline` | all of the above + `drizzlepac`, `stwcs`, `photutils`, `astroscrappy`, `lenstronomy`, `h5py`, `pyyaml` (optional: `agel-data-compliance`) |
| `kcwi_lensfit` | `numpy`, `scipy`, `astropy`, `matplotlib`, `ppxf`, plus Tkinter for the GUI (no MAST account needed) |

> **drizzlepac note:** `drizzlepac` has compiled C extensions. Installing via
> conda (`conda-forge`) is strongly recommended over pip, which may fail on some
> platforms. If the environment solve is slow, try
> [mamba](https://mamba.readthedocs.io) as a drop-in replacement:
> `mamba env create -f environment.yml`.

For `agel_xmatch` and `hst_pipeline`, a free [MAST account](https://auth.mast.stsci.edu/login) with `astroquery`
credentials configured is required for any step that downloads HST or JWST data. `kcwi_lensfit` works on
already-reduced local cubes; its stellar-population template libraries (E-MILES, etc.) are downloaded once on
first use to `~/.cache/kcwilensfit`.

---

## Data organisation (hst_pipeline)

The HST pipeline keeps code and data separate and writes, per target:

```
MAIN_DIR/
└── {AGEL_name}/
    ├── pipeline_config.yaml  README.md
    └── HST/
        └── {filter}/                  combined products of that filter
            └── {proposal_id}_{filter}/    raw FLC/FLT of one proposal
```

File names carry every contributing proposal ID, the camera and a data level
(L1 one visit, L2 mosaic, L3 derived). See the preface note in
[hst_pipeline/README.md](hst_pipeline/README.md) for building this tree from a
MAST observation CSV and the AGEL parent catalogue.

---

## License

MIT
