# Humid Air for PHP

[![Tests](https://github.com/michaelbmuller/humid-air-php/actions/workflows/ci.yml/badge.svg)](https://github.com/michaelbmuller/humid-air-php/actions/workflows/ci.yml)
[![Latest version](https://img.shields.io/packagist/v/michaelbmuller/humid-air)](https://packagist.org/packages/michaelbmuller/humid-air)
[![PHP version](https://img.shields.io/packagist/dependency-v/michaelbmuller/humid-air/php)](https://packagist.org/packages/michaelbmuller/humid-air)
[![License](https://img.shields.io/packagist/l/michaelbmuller/humid-air)](LICENSE)

Properties of humid (moist) air as a real gas, from the IAPWS Guideline on an Equation of State for
Humid Air in Contact with Seawater and Ice, Consistent with the IAPWS Formulation 2008 for the
Thermodynamic Properties of Seawater
([G8-10](https://iapws.org/technical-guidance/release/SeaAir)): density, enthalpy, entropy, heat
capacities, speed of sound, relative humidity, dew point, and wet bulb.

```bash
composer require michaelbmuller/humid-air
```

The water in the air is calculated with [iapws-95](https://github.com/michaelbmuller/iapws-95-php),
which G8-10 specifies, and ice with [iapws-ice](https://github.com/michaelbmuller/iapws-ice-php).

## Usage

```php
use HumidAir\HumidAir;

$air = HumidAir::fromRelativeHumidity(pressure: 0.101325, temperature: 298.15, relativeHumidity: 0.5);

$air->humidityRatio;           // 0.00992722 kg/kg
$air->density;                 // 1.17733 kg/m³
$air->specificEnthalpy;        // 49.9316 kJ/kg of humid air
$air->enthalpyPerDryAir();     // 50.4273 kJ/kg of dry air
$air->speedOfSound;            // 347.102 m/s
$air->dewPointTemperature();   // 287.017 K
$air->wetBulbTemperature();    // 291.034 K
```

The humidity can be given in several ways, each with the pressure and temperature:

```php
HumidAir::dry(0.101325, 298.15);
HumidAir::saturated(0.101325, 298.15);
HumidAir::fromHumidityRatio(0.101325, 298.15, 0.01);    // kg of water per kg of dry air
HumidAir::fromRelativeHumidity(0.101325, 298.15, 0.5);  // 0 to 1
HumidAir::fromDewPoint(0.101325, 298.15, 285.0);        // K, or the frost point below freezing
HumidAir::fromWetBulb(0.101325, 298.15, 290.0);         // K
```

Units are MPa, K, kJ/kg, kJ/(kg·K), m³/kg, kg/m³, and m/s, with isothermal compressibility in 1/MPa
and isobaric expansivity in 1/K. Subtract 273.15 for °C.

For inputs and results in other units, such as psia, °F, and Btu/lb, use `HumidAirProperties` in
[iapws-units](https://github.com/michaelbmuller/iapws-units-php#humid-air), which wraps this package.

Each `State` has the pressure, temperature, density, specific volume, specific internal energy,
enthalpy, entropy, isobaric and isochoric heat capacities, speed of sound, isothermal
compressibility, isobaric expansivity, chemical potential of water (`null` for dry air), and
composition: `humidityRatio`, `waterMassFraction`, `airMassFraction`, `waterMoleFraction`, and
`waterPartialPressure`. `relativeHumidity()`, `dewPointTemperature()`, `wetBulbTemperature()`, and
`specificGibbsEnergy()` are calculated when called; the dew point and wet bulb take a few
milliseconds each.

### Per kilogram of humid air or of dry air

The specific properties, such as `specificEnthalpy`, are per kilogram of humid air, as in G8-10.
Psychrometric charts and tables use a kilogram of dry air: for those, call `enthalpyPerDryAir()`,
`entropyPerDryAir()`, and `volumePerDryAir()`.

The enthalpy and entropy of dry air are zero at 273.15 K and 0.101325 MPa, and those of liquid
water at its triple point. Other sources can use other zero points, so compare differences.

## Definitions

- **Relative humidity** is the mole fraction of water over that in saturated air at the same
  pressure and temperature. Weather reports usually give it relative to liquid water even below
  freezing; here saturation below freezing is over ice, so the values there are higher.
- **Above the boiling point**, such as above 100 °C at atmospheric pressure, air can hold any amount
  of water and can't be saturated. Relative humidity there is the partial pressure of water over
  its vapor pressure, and stays below 1.
- **Wet bulb** is the thermodynamic wet-bulb temperature, that of adiabatic saturation, with ice
  below freezing. A wet-bulb thermometer only approximates it.

## Coverage

- 193 K to 473 K (−80 °C to 200 °C) and 1e-9 MPa (`Constants::MINIMUM_PRESSURE`) to 5 MPa, from dry
  air to saturated air. Inputs outside that range throw `HumidAir\Exceptions\OutOfRangeException`,
  as does more water than the air can hold (fog), and a dew point or wet bulb below 193 K.
- Checked against every verification value in G8-10 (Tables 13, 14, and 15) at 200 K, 300 K, and
  400 K. iapws-ice is checked against the ice values in IAPWS R10-06(2009) Table 6.
- Near atmospheric pressure, from 203 K to 328 K, compared with CoolProp 8.2.0, which uses the
  ASHRAE RP-1485 model: humidity ratios at the same relative humidity agree to within 0.02 %,
  volumes to 0.004 %, dew points to 0.002 K, and wet bulbs to 0.001 K. The models differ more at
  high pressure: up to about 0.2 % in the humidity ratio at 0.5 to 5 MPa.
- G8-10 gives no overall uncertainty for humid air. For dry air it gives 0.1 % in density, 0.2 % in
  speed of sound, and 1 % in heat capacity, and the partial pressure of water in saturated air is
  within 0.5 % of measurements up to 50 kg/m³.
- A negative humidity ratio or a relative humidity outside 0 to 1 throws
  `HumidAir\Exceptions\InvalidArgumentException`, and a solver that fails to converge throws
  `HumidAir\Exceptions\ConvergenceException`. All exceptions implement
  `HumidAir\Exceptions\ExceptionInterface`.

Not included: viscosity, thermal conductivity, seawater, and fog.

## Public API

`HumidAir`, `State`, `Constants`, and the exceptions are the public API and follow semantic
versioning. Until 1.0.0, a minor release such as 0.2.0 can change it; patch releases won't.
Everything marked `@internal`, including the classes in `HumidAir\Equations` and
`HumidAir\Support` and the `State` constructor, may change in any release.

## Testing

```bash
composer test
composer analyse
composer format
```

## Contributing

Bug reports and pull requests are welcome. See [CONTRIBUTING.md](CONTRIBUTING.md), and report
incorrect results or security problems as described in [SECURITY.md](SECURITY.md).

## License

MIT. See [LICENSE](LICENSE).
