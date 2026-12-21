# Changelog

## v0.2.3 — private research preview

- Added direct official Linux GCTA 1.95.4 and OSCA 1.22 access via `hga native`, including the pinned supplemental OSCA runtime libraries.
- Verified additional GCTA functionality on synthetic inputs: sparse GRM, quantitative fastGWA, bivariate GREML, HE regression and PCA. Binary fastGWA-GLMM was not validated (local timeout).
- Verified OSCA BOD conversion, ORM, OREML, MOA and MOMENT on synthetic inputs. Full functionality and scientific results are not inferred from smoke tests.
- Documented Windows, macOS and Linux core installation, optional external backends, isolated single-cell setup, one agent Skill and three MCP tools.
- Fixed clean CI builds by letting pip provision the wheel's declared build dependencies in an isolated build environment.
- Package contains only allowlisted source and its wheel. No data, third-party executables, clinical claims or PyPI publication.
