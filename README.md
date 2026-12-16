# RockPrint ◈

**Read the rock.** A free, interactive first-pass petrophysics studio for LAS and CSV well logs. Built with Python, Streamlit, Plotly, NumPy and pandas.

## v1.1 — Animated workstation

- 3D property column: rotate and zoom a cylindrical visualization of interpreted log samples; play the progressive depth reveal. The radius is arbitrary, and no lateral geology is inferred.
- Depth scanner: synchronized moving depth cursor across gamma ray, selected property and pay classification.
- Pay cutoff playback: animate changes to minimum effective porosity while holding the selected shale and water saturation cutoffs fixed; computed net pay uses exact clipped sample supports.
- Compact workstation navigation; render only the chosen view.
- Animation views accept up to 800 samples per selected interval to bound browser memory. Narrow the interval for larger wells; static interpretation continues using the full dataset.
- Use Play/Pause and the frame slider in the Plotly figure. The 3D property view is a visualization of one well, not a 3D geomodel.
- The new animation implementation is separate from the existing interpretation engine. Live browser playback has not yet been validated.

## Deploy on Streamlit Community Cloud
1. Extract the ZIP. Create a public GitHub repository named `RockPrint`.
2. Upload the contents of the extracted folder to the repository root, including `app.py`, `engine.py`, `charts.py`, `visuals.py`, `requirements.txt`, `sample_well.csv`, and `.streamlit/config.toml` (optional theme). Do not upload confidential field data.
3. Go to https://share.streamlit.io/, choose Create app, select your repository and branch, and set the main file path to `app.py`.
4. Deploy. The default screen contains a synthetic well and needs no external data or API key.

Local launch:
```bash
python -m pip install -r requirements.txt
python -m streamlit run app.py
```

## Inputs
Required curves: DEPTH (measured depth, m or ft), GR (API), RHOB (g/cm³ or kg/m³), RT (deep formation resistivity, Ω·m). Optional NPHI (fraction or percent). Select curve aliases and confirm units in the sidebar. LAS 1.2/2.0 input is parsed using lasio; CSV supports headers and automatic delimiter detection. Blank/non-numeric values and common null sentinels become missing; custom null code is configurable. Duplicate depth samples are averaged and reported. Uploads limited to 25 MB and 150,000 rows. Public cloud uploads are processed on the hosting server; use synthetic or authorized data only.

## Methods & limits
- Linear GR shale volume, clipped to [0,1]. Density porosity uses user-defined matrix and fluid densities. Density porosity outside [0,0.65] is invalid. Optional arithmetic mean of compatible density/neutron porosity; no automatic matrix correction. Effective porosity = max(0, PHIT − Vsh × shale porosity), bounded to 0.65.
- Archie: Sw = (a Rw / (phi_e^m Rt))^(1/n), capped at 1. Requires positive Rt, phi_e and parameters. Raw values and QC flags retained for audit. Rw must be specified at formation temperature. Archie assumes clean formation: conductive clay, gas, invasion, wrong lithology or poor borehole conditions can invalidate results. The simple shale porosity correction is not a shale conductivity correction.
- Cutoff-defined net reservoir and net pay; unknown coverage is excluded from net and included in gross. Thickness is calculated over midpoint sample supports, clipped at log endpoints and selected zone. Gaps > 1.5 times median spacing are not bridged. This heuristic assumes approximately regular sampling; review irregularly sampled logs.
- All thicknesses are measured-depth intervals, not true vertical or stratigraphic thickness. HCPHI thickness sum is a hydrocarbon pore-thickness proxy, not a reserve volume. No permeability or economic producibility model. Net pay is a screening label, not a commercial reserve determination.
- Pickett plot shows Archie reference lines, not a fitted Rw. Sensitivity heatmap varies porosity and Sw cutoff while holding shale cutoff fixed. It is not probabilistic uncertainty.
- Plotly charts can be exported as PNG using the chart toolbar; interpreted data, pay intervals and settings can be downloaded.

Reference: AAPG Wiki, [Standard interpretation](https://wiki.aapg.org/Standard_interpretation); [lasio documentation](https://lasio.readthedocs.io/en/stable/).

## Validation
Run `python -m pip install pytest` and `python -m pytest -q` from the repository root. Eight tests passed in the authoring environment: analytical Archie case, interval clipping, gaps, invalid input, unit conversion/duplicate handling, sensitivity monotonicity, chart construction and zero pay. Python source compiled. Streamlit and lasio are not installed in that environment; actual browser and LAS ingestion were not exercised. Verify deployment and your input curves before use.

Default synthetic case: 120 m MD gross, 72.25 m net reservoir, 60.25 m cutoff-defined pay, 50.21% pay/gross, 19.52% mean effective porosity in pay, 30.75% mean Sw in pay.
