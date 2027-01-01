<?php

namespace HumidAir\Support;

use HumidAir\Constants;
use HumidAir\Equations\EquationOfState;
use HumidAir\Equations\Saturation;
use HumidAir\Exceptions\ConvergenceException;
use HumidAir\Exceptions\OutOfRangeException;
use HumidAir\State;

/**
 * Dew point, wet bulb, and the composition they give.
 *
 * @internal Not part of the public API; it may change in any release.
 */
final class Psychrometrics
{
    private const float TEMPERATURE_TOLERANCE = 1e-10;

    private const float BOILING_MARGIN = 1e-7;

    /**
     * The dew point or frost point (K) of a state.
     *
     * @throws OutOfRangeException
     * @throws ConvergenceException
     */
    public static function dewPoint(State $state): float
    {
        $lowest = Constants::MINIMUM_TEMPERATURE;
        $valueAt = fn (float $temperature): float => log(Saturation::waterMoleFraction($state->pressure, $temperature) / $state->waterMoleFraction);

        if ($state->waterMoleFraction <= 0.0 || $valueAt($lowest) > 0.0) {
            throw new OutOfRangeException("The dew point is below {$lowest} K.");
        }

        $highest = Saturation::boilingTemperature($state->pressure, $state->temperature);
        $highestValue = $valueAt($highest);

        // Saturated air is at its dew point, and pure water vapor boils at it.
        if ($highestValue <= 1e-12) {
            return $highest;
        }

        return RootFinder::brent($valueAt, $lowest, $highest, $valueAt($lowest), $highestValue, self::TEMPERATURE_TOLERANCE);
    }

    /**
     * The thermodynamic wet-bulb temperature (K) of a state.
     *
     * @throws OutOfRangeException
     * @throws ConvergenceException
     */
    public static function wetBulb(State $state): float
    {
        $lowest = Constants::MINIMUM_TEMPERATURE;
        $valueAt = fn (float $wetBulb): float => self::saturationImbalance($state, $wetBulb);
        $highest = Saturation::boilingTemperature($state->pressure, $state->temperature);

        // Pure water vapor cools to its boiling point as liquid is added.
        if ($state->airMassFraction <= 0.0) {
            return $highest;
        }

        // Just below boiling, so that the condensed phase is not taken for vapor by round-off.
        if ($highest < $state->temperature) {
            $highest -= self::BOILING_MARGIN;
        }

        $lowestValue = $highest > $lowest ? $valueAt($lowest) : INF;

        if ($lowestValue > 0.0) {
            throw new OutOfRangeException("The wet-bulb temperature is below {$lowest} K.");
        }

        $highestValue = $valueAt($highest);

        // Saturated air is at its wet bulb.
        if ($highestValue <= 1e-10) {
            return $highest;
        }

        return RootFinder::brent($valueAt, $lowest, $highest, $lowestValue, $highestValue, self::TEMPERATURE_TOLERANCE);
    }

    /**
     * The mass fraction of water in air at pressure (MPa) and temperature (K) with a wet-bulb
     * temperature (K).
     *
     * @throws OutOfRangeException when even dry air has a higher wet bulb
     * @throws ConvergenceException
     */
    public static function waterFromWetBulb(float $pressure, float $temperature, float $wetBulb): float
    {
        $highest = Saturation::massFraction(Saturation::waterMoleFraction($pressure, $temperature));
        $valueAt = fn (float $water): float => self::saturationImbalance(EquationOfState::state($pressure, $temperature, $water), $wetBulb);

        if ($wetBulb >= $temperature) {
            return $highest;
        }

        $dryValue = $valueAt(0.0);
        $highestValue = $valueAt($highest);

        // The wet bulb rises with humidity, so the imbalance at a fixed wet bulb falls.
        if ($dryValue < 0.0 || $highestValue > 0.0) {
            throw new OutOfRangeException("No humid air at {$pressure} MPa and {$temperature} K has a wet-bulb temperature of {$wetBulb} K.");
        }

        return RootFinder::brent($valueAt, 0.0, $highest, $dryValue, $highestValue, 1e-15);
    }

    /**
     * The enthalpy of saturated air at a trial wet bulb less that of the air and the water added to
     * saturate it, per kilogram of saturated air and times the mass fraction of dry air in the
     * original air (kJ/kg), which keeps it finite for pure water vapor. It rises with the trial
     * temperature and is zero at the wet bulb.
     */
    private static function saturationImbalance(State $state, float $wetBulb): float
    {
        $water = Saturation::massFraction(Saturation::waterMoleFraction($state->pressure, $wetBulb));
        $saturated = EquationOfState::state($state->pressure, $wetBulb, $water);
        [, $condensedEnthalpy] = Saturation::condensedPhase($state->pressure, $wetBulb);

        // A kilogram of saturated air holds saturatedAir / air of the original air; the rest is
        // added water.
        $air = $state->airMassFraction;
        $saturatedAir = $saturated->airMassFraction;

        return $air * $saturated->specificEnthalpy - $saturatedAir * $state->specificEnthalpy - ($air - $saturatedAir) * $condensedEnthalpy;
    }
}
