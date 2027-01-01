# Changelog

All notable changes to this package are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow
[Semantic Versioning](https://semver.org/).

## [Unreleased]

## [0.1.1] - 2027-01-01

### Changed

- Ice is calculated with [iapws-ice](https://github.com/michaelbmuller/iapws-ice-php), now a
  dependency, instead of a copy of the equation here. Results are the same to within rounding.

## [0.1.0] - 2027-01-01

First release.

### Added

- The IAPWS G8-10 equation of state of humid air, verified against its Tables 13, 14, and 15.
- Dry and saturated air, and states from pressure, temperature, and a humidity ratio, relative
  humidity, dew point, or wet bulb.
- Relative humidity, dew point (frost point below freezing), and thermodynamic wet bulb, with
  saturation over ice below freezing from IAPWS R10-06(2009).
- Properties per kilogram of humid air, with enthalpy, entropy, and volume per kilogram of dry air.

[Unreleased]: https://github.com/michaelbmuller/humid-air-php/compare/v0.1.1...HEAD
[0.1.1]: https://github.com/michaelbmuller/humid-air-php/compare/v0.1.0...v0.1.1
[0.1.0]: https://github.com/michaelbmuller/humid-air-php/releases/tag/v0.1.0
