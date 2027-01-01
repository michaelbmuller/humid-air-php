<?php

namespace HumidAir;

use HumidAir\Equations\EquationOfState;
use HumidAir\Equations\Saturation;
use HumidAir\Exceptions\ConvergenceException;
use HumidAir\Exceptions\InvalidArgumentException;
use HumidAir\Exceptions\OutOfRangeException;
use HumidAir\Support\Psychrometrics;

/**
 * Properties of humid air as a real gas, from IAPWS G8-10.
 *
 * Units: pressure MPa, temperatures K, humidity ratio kg of water per kg of dry air, relative
 * humidity 0 to 1.
 *
 * Covers 193 K to 473 K and up to 5 MPa, from dry air to saturated air. Air with more water than
 * saturated air holds, which would be fog, throws OutOfRangeException.
 */
final class HumidAir
{
    /** Lets the composition of a saturated state be used to get the same state back. */
    private const float SATURATION_ROUND_OFF = 1e-9;

    /**
     * Dry air at pressure (MPa) and temperature (K).
     *
     * @throws OutOfRangeException
     * @throws ConvergenceException
     */
    public static function dry(float $pressure, float $temperature): State
    {
        self::assertRange($pressure, $temperature);

        return EquationOfState::state($pressure, $temperature, 0.0);
    }

    /**
     * Saturated air at pressure (MPa) and temperature (K), in equilibrium with liquid water, or
     * with ice below the freezing point.
     *
     * @throws OutOfRangeException also when the vapor pressure of water is above the pressure
     * @throws ConvergenceException
     */
    public static function saturated(float $pressure, float $temperature): State
    {
        self::assertRange($pressure, $temperature);
        $moleFraction = Saturation::waterMoleFraction($pressure, $temperature);

        if ($moleFraction >= 1.0) {
            throw new OutOfRangeException("Air cannot be saturated at {$pressure} MPa and {$temperature} K, where the vapor pressure of water is above the pressure.");
        }

        return EquationOfState::state($pressure, $temperature, Saturation::massFraction($moleFraction));
    }

    /**
     * Humid air at pressure (MPa), temperature (K), and humidity ratio (kg of water per kg of dry
     * air).
     *
     * @throws OutOfRangeException
     * @throws InvalidArgumentException for a negative humidity ratio
     * @throws ConvergenceException
     */
    public static function fromHumidityRatio(float $pressure, float $temperature, float $humidityRatio): State
    {
        self::assertRange($pressure, $temperature);

        if (! ($humidityRatio >= 0.0 && is_finite($humidityRatio))) {
            throw new InvalidArgumentException('Humidity ratio '.self::number($humidityRatio).' is not a finite number of at least 0.');
        }

        $highest = Saturation::massFraction(Saturation::waterMoleFraction($pressure, $temperature));
        $water = $humidityRatio / (1.0 + $humidityRatio);

        if ($water > $highest * (1.0 + self::SATURATION_ROUND_OFF)) {
            throw new OutOfRangeException("Air at {$pressure} MPa and {$temperature} K holds at most ".self::number($highest / (1.0 - $highest)).' kg of water per kg of dry air, less than '.self::number($humidityRatio).'.');
        }

        return EquationOfState::state($pressure, $temperature, $water);
    }

    /**
     * Humid air at pressure (MPa), temperature (K), and relative humidity (0 to 1), defined as in
     * State::relativeHumidity().
     *
     * @throws OutOfRangeException
     * @throws InvalidArgumentException for a relative humidity outside 0 to 1
     * @throws ConvergenceException
     */
    public static function fromRelativeHumidity(float $pressure, float $temperature, float $relativeHumidity): State
    {
        self::assertRange($pressure, $temperature);

        if (! ($relativeHumidity >= 0.0 && $relativeHumidity <= 1.0)) {
            throw new InvalidArgumentException('Relative humidity '.self::number($relativeHumidity).' is outside 0 to 1.');
        }

        $moleFraction = $relativeHumidity * Saturation::referenceMoleFraction($pressure, $temperature);

        if ($moleFraction > 1.0 + self::SATURATION_ROUND_OFF) {
            throw new OutOfRangeException("Relative humidity {$relativeHumidity} at {$pressure} MPa and {$temperature} K is above that of pure water vapor, ".self::number($relativeHumidity / $moleFraction).'.');
        }

        return EquationOfState::state($pressure, $temperature, Saturation::massFraction(min($moleFraction, 1.0)));
    }

    /**
     * Humid air at pressure (MPa), temperature (K), and dew point, or frost point below freezing (K).
     *
     * @throws OutOfRangeException also for a dew point above the temperature
     * @throws ConvergenceException
     */
    public static function fromDewPoint(float $pressure, float $temperature, float $dewPoint): State
    {
        self::assertRange($pressure, $temperature);
        self::assertRange($pressure, $dewPoint);

        if ($dewPoint > $temperature || Saturation::vaporPressure($dewPoint) > $pressure * (1.0 + self::SATURATION_ROUND_OFF)) {
            throw new OutOfRangeException("Air at {$pressure} MPa and {$temperature} K cannot have a dew point of {$dewPoint} K.");
        }

        return EquationOfState::state($pressure, $temperature, Saturation::massFraction(Saturation::waterMoleFraction($pressure, $dewPoint)));
    }

    /**
     * Humid air at pressure (MPa), temperature (K), and thermodynamic wet-bulb temperature (K).
     *
     * @throws OutOfRangeException also for a wet bulb above the temperature, or below that of dry air
     * @throws ConvergenceException
     */
    public static function fromWetBulb(float $pressure, float $temperature, float $wetBulb): State
    {
        self::assertRange($pressure, $temperature);
        self::assertRange($pressure, $wetBulb);

        if ($wetBulb > $temperature || Saturation::vaporPressure($wetBulb) >= $pressure) {
            throw new OutOfRangeException("Air at {$pressure} MPa and {$temperature} K cannot have a wet-bulb temperature of {$wetBulb} K.");
        }

        return EquationOfState::state($pressure, $temperature, Psychrometrics::waterFromWetBulb($pressure, $temperature, $wetBulb));
    }

    private static function assertRange(float $pressure, float $temperature): void
    {
        if (! ($temperature >= Constants::MINIMUM_TEMPERATURE && $temperature <= Constants::MAXIMUM_TEMPERATURE)) {
            throw new OutOfRangeException('Temperature '.self::number($temperature).' K is outside the range of IAPWS G8-10, 193 K to 473 K.');
        }

        if (! ($pressure >= Constants::MINIMUM_PRESSURE && $pressure <= Constants::MAXIMUM_PRESSURE)) {
            throw new OutOfRangeException('Pressure '.self::number($pressure).' MPa is outside the range of IAPWS G8-10, up to 5 MPa.');
        }
    }

    /**
     * A number for a message; var_export() keeps NaN from raising a warning on PHP 8.5.
     */
    private static function number(float $value): string
    {
        return var_export($value, true);
    }
}
