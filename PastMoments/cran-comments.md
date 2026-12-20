## Resubmission

This is a resubmission of PastMoments 0.1, originally submitted on
2026-11-01. The version has been incremented to 0.1.1.

In response to the review:

- Added Didier (2026) <doi:10.64898/2026.08.16.745082> to the Description
  field. The DOI and bibliographic metadata were verified with Crossref.
- Made the plotting examples self-contained and removed the only dontrun
  wrapper. All executable help examples run in under five seconds per
  topic, including the optional palaeoverse example when installed.
- Audited graphical parameters, options and working directories. Strengthened
  graphical parameter restoration on normal and error exits, with on.exit()
  registered immediately after saving the parameters. Added regression tests
  and ensured example/test graphics devices close on error. No scientific
  methods or numerical calculations were changed.
- Regenerated the help files with roxygen2 8.0.0.

## Test environments and results

All checks below concern PastMoments 0.1.1 and were completed on 2026-11-23.

- Fedora Linux 45 x86_64, R 4.6.2, with `R CMD check --as-cran`:
  0 errors, 0 warnings, 1 note (New submission).
- Windows Server 2022 x64, R-devel (2026-11-17 r90926 ucrt), via Win-builder:
  0 errors, 0 warnings, 1 note. The note concerns New submission and the surname
  "Didier", which is correctly spelled and refers to the author of the cited
  methodological paper.
- macOS Tahoe 26.7.2 ARM64, R-devel (2026-11-21 r90959), via R-hub,
  with `--no-manual --as-cran`: 0 errors, 0 warnings, 0 notes.

Examples and tests passed on all three platforms. Linux and macOS each report
505 passing assertions, with no failures, warnings or skipped tests.
PDF and HTML manuals passed on Linux and Windows. The macOS run used
`--no-manual`; it does not provide an additional PDF manual check.

The macOS plotting example took 0.730 seconds, including its optional
geological scale. All suggested packages were available for that check.

R-hub results:
https://github.com/r-hub2/powerful-turkey-PastMoments/actions/runs/45247549507
