# Local front-end asset bundle

Prepared on 2026-09-23. Step 3 wired the six main pages to this directory; the stage in the manifest records the state when the bundle was created. For the wiring results, see local_env/reports/static-switch-step3.md in the workspace.

## Pinned versions and entry points

The paths below are relative to this directory. Django templates reference them with `{% static 'vendor/...' %}`, which avoids hard-coded domains or deployment prefixes.

| Package | Version | Entry points |
|---|---|---|
| jQuery | 3.6.0 | `jquery/3.6.0/dist/jquery.min.js` |
| Bootstrap 4 | 4.3.1 | `bootstrap/4.3.1/dist/css/bootstrap.min.css`, `dist/js/bootstrap.min.js` or `dist/js/bootstrap.bundle.min.js` |
| Bootstrap 5 | 5.2.0 | `bootstrap/5.2.0/dist/css/bootstrap.min.css`, `dist/js/bootstrap.min.js` or `dist/js/bootstrap.bundle.min.js` |
| Popper 1 | 1.15.0 | `popper.js/1.15.0/dist/umd/popper.min.js` |
| Popper 2 | 2.11.5 | `popper-core/2.11.5/dist/umd/popper.min.js` |
| DataTables core | 1.11.5 | `datatables.net/1.11.5/js/jquery.dataTables.min.js` |
| DataTables default styling | 1.11.5 | `datatables.net-dt/1.11.5/css/jquery.dataTables.min.css`, with `images/` |
| chroma-js | 2.4.2 | `chroma-js/2.4.2/chroma.min.js` |
| PapaParse | 5.3.0 | `papaparse/5.3.0/papaparse.min.js` |
| Font Awesome | 4.7.0 | `font-awesome/4.7.0/css/font-awesome.min.css`, with `fonts/` |
| Plotly | 1.58.5 | `plotly.js-dist-min/1.58.5/plotly.min.js` |
| ECharts | 5.5.0 | `echarts/5.5.0/dist/echarts.min.js`, `dist/extension/dataTool.min.js` |
| bootstrap-autocomplete | 2.3.7 | `bootstrap-autocomplete/2.3.7/dist/latest/bootstrap-autocomplete.min.js` |
| Lineicons (npm package version) | 1.0.2 | `lineicons/1.0.2/lineicons.css`, with `fonts/` |

## Switching constraints

- Each page loads only one jQuery and one compatible set of Bootstrap CSS/JS. The two Bootstrap versions are candidates to choose from per page; they are not loaded together.
- The Bootstrap bundle already includes Popper; when using the bundle, do not load a separate Popper or another copy of Bootstrap JS.
- Bootstrap 5 `data-bs-*` attributes differ from the old templates' `data-*`. The home page and feature pages must be verified separately; do not do a bulk string replacement only.
- DataTables CSS/JS versions are consistent; the sorting icons required by the CSS are included.
- ECharts uses the 5.5.0 core and the dataTool from the same package; the other 5.3.0 copy on the original site should no longer overwrite the global object.
- Lineicons is the CSS/font combination from the same upstream release and includes the `lni-chevron-up` and `lni-stats-up` used by the pages. Switch the whole set; do not pair these fonts with the old CSS.
- This time a compatible baseline was chosen based on the existing interfaces; it is not claimed that every package is the latest or still maintained. Dependency support and upgrade assessment will be scheduled separately before formal deployment.

## Source, integrity and license

`manifest.json` records, for each package, the official npm registry metadata URL, upstream repository, archive URL, registry integrity value, archive SHA-256, license declaration, and the SHA-256 of each distributed file.

Only selected files from the archives were read; `npm install` and in-package install scripts were not run. Vendor JS/CSS/font files keep their original bytes; Lineicons only had its directory layout adjusted, and the CSS relative font paths remain valid.

Each package directory includes the upstream `package.json` and license/NOTICE. Font Awesome's official license scope statement, the standard MIT/OFL full texts, and the attribution notes are kept separately; the standard texts do not pose as the publisher's original LICENSE files. The full Popper 1 license comes from the corresponding upstream version tag.

## Verification and current boundaries

The workspace file `local_env/reports/vendor-verification.json` records file digests, JavaScript syntax, CSS relative dependencies, source maps, and local HTTP checks; `vendor-font-verification.json` records font structure and required-glyph checks.

The upstream Lineicons font's post table contains two extra bytes, and FontTools gives a non-fatal warning; this is recorded and the font was not re-encoded. The glyph cmap check passed; actual in-browser rendering is to be accepted after the pages are switched.

This bundle itself does not require visitors to connect to npm, GitHub, or public CDNs; those addresses are only download sources. The six main pages have been switched to it, and the local resource URL and load-order checks passed; historical unrouted templates are kept as they were. Real-browser functional and visual checks, and cross-region access tests after formal deployment, still need to be completed later.
