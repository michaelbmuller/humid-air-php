<?php

namespace HumidAir\Equations;

use HumidAir\Constants;
use HumidAir\Exceptions\ConvergenceException;
use HumidAir\Support\RootFinder;
use Iapws95\Constants as WaterConstants;
use Iapws95\Exceptions\OutOfRangeException as WaterOutOfRangeException;
use Iapws95\Water;

/**
 * Equilibrium of humid air with liquid water or ice, G8-10 Eqs. (12) and (13).
 *
 * @internal Not part of the public API; it may change in any release.
 */
final class Saturation
{
    private const int MAXIMUM_ITERATIONS = 100;

    /**
     * Mole fraction of water in saturated air at pressure (MPa) and temperature (K): 1 when the
     * vapor pressure of water is at least the pressure, so that no composition condenses.
     *
     * @throws ConvergenceException
     */
    public static function waterMoleFraction(float $pressure, float $temperature): float
    {
        $vaporPressure = self::vaporPressure($temperature);

        if ($pressure <= $vaporPressure) {
            return 1.0;
        }

        [$target] = self::condensedPhase($pressure, $temperature);
        $scale = 1000.0 * Constants::MOLAR_MASS_WATER / (Constants::MOLAR_GAS_CONSTANT * $temperature);

        // The chemical potential is nearly linear in ln x with slope RT/M, exactly so for an ideal
        // gas, which gives the first step; the later ones use the secant slope.
        $logarithm = log($vaporPressure / $pressure);
        $previous = null;

        for ($iteration = 0; $iteration < self::MAXIMUM_ITERATIONS; $iteration++) {
            $potential = EquationOfState::state($pressure, $temperature, self::massFraction(exp($logarithm)))->waterChemicalPotential ?? 0.0;
            $residual = ($potential - $target) * $scale;
            $slope = $previous === null || $previous[0] === $logarithm ? 1.0 : ($residual - $previous[1]) / ($logarithm - $previous[0]);
            $next = min($logarithm - $residual / ($slope > 0.2 && $slope < 5.0 ? $slope : 1.0), 0.0);
            $change = abs($next - $logarithm);

            if ($change < 1e-13 || ($change < 1e-10 && $previous !== null && $change >= abs($logarithm - $previous[0]))) {
                return exp($next);
            }

            $previous = [$logarithm, $residual];
            $logarithm = $next;
        }

        throw new ConvergenceException("Saturation did not converge at {$pressure} MPa and {$temperature} K.");
    }

    /**
     * Mole fraction of water at a relative humidity of 1: that in saturated air, or the vapor
     * pressure of water over the pressure where that is above 1 and no air is saturated. The two
     * meet where the vapor pressure equals the pressure.
     *
     * @throws ConvergenceException
     */
    public static function referenceMoleFraction(float $pressure, float $temperature): float
    {
        $ratio = self::vaporPressure($temperature) / $pressure;

        return $ratio >= 1.0 ? $ratio : self::waterMoleFraction($pressure, $temperature);
    }

    /**
     * The temperature (K) where the vapor pressure of water equals the pressure (MPa), which bounds
     * the dew point and the wet bulb, or the highest temperature if that is lower.
     *
     * @throws ConvergenceException
     */
    public static function boilingTemperature(float $pressure, float $highest): float
    {
        $lowest = Constants::MINIMUM_TEMPERATURE;
        $valueAt = fn (float $temperature): float => log(self::vaporPressure($temperature) / $pressure);
        $highestValue = $valueAt($highest);

        if ($highestValue <= 0.0) {
            return $highest;
        }

        $lowestValue = $valueAt($lowest);

        return $lowestValue >= 0.0 ? $lowest : RootFinder::brent($valueAt, $lowest, $highest, $lowestValue, $highestValue, 1e-12);
    }

    /**
     * Specific Gibbs energy and specific enthalpy (kJ/kg) of the stable condensed phase, liquid
     * water or ice, at pressure (MPa) and temperature (K).
     *
     * @return array{float, float}
     */
    public static function condensedPhase(float $pressure, float $temperature): array
    {
        $ice = null;

        if ($temperature < WaterConstants::TRIPLE_POINT_TEMPERATURE) {
            [$gibbs, $enthalpy] = Ice::properties(1e6 * $pressure, $temperature);
            $ice = [$gibbs / 1000.0, $enthalpy / 1000.0];
        }

        try {
            $state = Water::fromPressureAndTemperature($pressure, $temperature);
        } catch (WaterOutOfRangeException $exception) {
            // Below 273.15 K, IAPWS-95 rejects pressures where water is ice.
            return $ice ?? throw $exception;
        }

        $liquid = [$state->specificGibbsEnergy(), $state->specificEnthalpy];

        return $ice !== null && $ice[0] < $liquid[0] ? $ice : $liquid;
    }

    /**
     * Mass fraction of water at a mole fraction of water, G8-10 Eq. (T71).
     */
    public static function massFraction(float $moleFraction): float
    {
        $water = $moleFraction * Constants::MOLAR_MASS_WATER;

        return $water / ($water + (1.0 - $moleFraction) * Constants::MOLAR_MASS_AIR);
    }

    /**
     * Pressure (MPa) of pure water vapor in equilibrium with liquid water, or with ice below the
     * triple point.
     */
    public static function vaporPressure(float $temperature): float
    {
        if ($temperature >= WaterConstants::TRIPLE_POINT_TEMPERATURE) {
            return Water::saturationPressure($temperature);
        }

        $theta = $temperature / WaterConstants::TRIPLE_POINT_TEMPERATURE;

        // Sublimation pressure, IAPWS R14-08(2011) Eq. (6).
        $pressure = 0.000611657 * exp((
            -0.212144006e2 * $theta ** 0.333333333e-2
            + 0.273203819e2 * $theta ** 0.120666667e1
            - 0.610598130e1 * $theta ** 0.170333333e1
        ) / $theta);

        // That fit is up to about 0.01 % from the equilibrium of the ice and vapor equations
        // used here, which would leave a step where saturated air becomes pure vapor.
        $scale = 1000.0 * Constants::MOLAR_MASS_WATER / (Constants::MOLAR_GAS_CONSTANT * $temperature);

        for ($step = 0; $step < 2; $step++) {
            $vapor = EquationOfState::state($pressure, $temperature, 1.0)->waterChemicalPotential ?? 0.0;
            $pressure *= exp((Ice::properties(1e6 * $pressure, $temperature)[0] / 1000.0 - $vapor) * $scale);
        }

        return $pressure;
    }
}
