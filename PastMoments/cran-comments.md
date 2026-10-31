## Initial CRAN submission

PastMoments 0.1 was checked on the following platforms on 2026-10-31:

- Fedora Linux 44 x86_64, R 4.6.1, with `R CMD check --as-cran`:
  0 errors, 0 warnings, 1 note (New submission).
- Windows Server 2022 x64, R-devel (2026-10-30 r90805), via Win-builder:
  0 errors, 0 warnings, 1 note (New submission).
- macOS Tahoe 26.6.2 ARM64, R-devel (2026-10-30 r90805), via R-hub,
  with `--no-manual --as-cran`: 0 errors, 0 warnings, 0 notes.

All checks concern the corrected version intended for submission. The only
note on Linux and Windows is that this is a new submission.

Examples and automated tests passed on all three platforms. The test suite
reported 407 passing assertions, with no failures, warnings or skipped tests,
on Linux and macOS. The PDF and HTML manuals passed on Linux and Windows;
the macOS check used `--no-manual`.
