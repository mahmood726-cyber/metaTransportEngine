# Changelog

All notable changes to this project are documented here.

Format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/)
and versioning follows [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Fixed
- Target prediction intervals now use the t distribution with k - p degrees of freedom, as `metafor::predict()` does
  for a model fitted with `test = "t"`. They previously used the normal quantile, so they equalled the confidence
  interval whenever tau^2 = 0. With no residual degrees of freedom the prediction interval is NA. Confidence
  intervals are unchanged.

### Added
- _(add new features here)_

### Changed
- _(add behavior changes here)_

### Fixed
- _(add bug fixes here)_

### Removed
- _(add removals here)_

### Security
- _(add security fixes here)_

---

<!-- Tagged releases live below this line. Template:

## [0.1.0] - YYYY-MM-DD

### Added
- Initial public release.

[Unreleased]: https://github.com/mahmood726-cyber/<repo>/compare/v0.1.0...HEAD
[0.1.0]: https://github.com/mahmood726-cyber/<repo>/releases/tag/v0.1.0
-->
