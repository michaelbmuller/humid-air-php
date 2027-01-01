<?php

namespace HumidAir\Equations;

use HumidAir\Constants;
use HumidAir\Exceptions\ConvergenceException;
use HumidAir\State;

/**
 * The equation of state of humid air, G8-10 Eq. (1) and Tables 5, 6, and 12.
 *
 * The composition is given by the mass fraction of water, 1 − A, since that keeps its precision in
 * nearly dry air.
 *
 * @internal Not part of the public API; it may change in any release.
 */
final class EquationOfState
{
    private const int MAXIMUM_ITERATIONS = 100;

    /**
     * The Helmholtz energy and its derivatives at mass fraction of water, temperature (K), and
     * density (kg/m³).
     *
     * For dry air and for pure water vapor the derivative by A diverges, and only its finite terms
     * are included.
     */
    public static function helmholtz(float $water, float $temperature, float $density): MixtureDerivatives
    {
        $air = 1.0 - $water;
        $zero = new HelmholtzDerivatives(0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
        $vapor = $water > 0.0 ? WaterVapor::helmholtz($temperature, $water * $density) : $zero;
        $dry = $air > 0.0 ? DryAir::helmholtz($temperature, $air * $density) : $zero;
        $mix = CrossVirial::helmholtz($air, $water, $temperature, $density);
        $vaporDensity = $water * $density;
        $airDensity = $air * $density;

        return new MixtureDerivatives(
            f: $water * $vapor->f + $air * $dry->f + $mix->f,
            fA: -$vapor->f - $vaporDensity * $vapor->fD + $dry->f + $airDensity * $dry->fD + $mix->fA,
            fT: $water * $vapor->fT + $air * $dry->fT + $mix->fT,
            fD: $water * $water * $vapor->fD + $air * $air * $dry->fD + $mix->fD,
            fAA: $density * (2.0 * $vapor->fD + $vaporDensity * $vapor->fDD + 2.0 * $dry->fD + $airDensity * $dry->fDD) + $mix->fAA,
            fAT: -$vapor->fT - $vaporDensity * $vapor->fTD + $dry->fT + $airDensity * $dry->fTD + $mix->fAT,
            fAD: -$water * (2.0 * $vapor->fD + $vaporDensity * $vapor->fDD) + $air * (2.0 * $dry->fD + $airDensity * $dry->fDD) + $mix->fAD,
            fTT: $water * $vapor->fTT + $air * $dry->fTT + $mix->fTT,
            fTD: $water * $water * $vapor->fTD + $air * $air * $dry->fTD + $mix->fTD,
            fDD: $water ** 3 * $vapor->fDD + $air ** 3 * $dry->fDD + $mix->fDD,
        );
    }

    /**
     * The state at pressure (MPa), temperature (K), and mass fraction of water, without checking
     * the range or that the air is not supersaturated.
     *
     * @throws ConvergenceException
     */
    public static function state(float $pressure, float $temperature, float $water): State
    {
        $density = self::density($pressure, $temperature, $water);
        $helmholtz = self::helmholtz($water, $temperature, $density);
        $slope = 2.0 * $helmholtz->fD + $density * $helmholtz->fDD;

        return new State(
            pressure: $pressure,
            temperature: $temperature,
            density: $density,
            waterMassFraction: $water,
            specificInternalEnergy: ($helmholtz->f - $temperature * $helmholtz->fT) / 1000.0,
            specificEnthalpy: ($helmholtz->f - $temperature * $helmholtz->fT + $density * $helmholtz->fD) / 1000.0,
            specificEntropy: -$helmholtz->fT / 1000.0,
            isobaricHeatCapacity: (-$temperature * $helmholtz->fTT + $temperature * $density * $helmholtz->fTD ** 2 / $slope) / 1000.0,
            isochoricHeatCapacity: -$temperature * $helmholtz->fTT / 1000.0,
            speedOfSound: sqrt($density * $density * ($helmholtz->fDD - $helmholtz->fTD ** 2 / $helmholtz->fTT) + 2.0 * $density * $helmholtz->fD),
            isothermalCompressibility: 1e6 / ($density * $density * $slope),
            isobaricExpansivity: $helmholtz->fTD / $slope,
            waterChemicalPotential: $water > 0.0
                ? ($helmholtz->f + $density * $helmholtz->fD - (1.0 - $water) * $helmholtz->fA) / 1000.0
                : null,
        );
    }

    /**
     * Density (kg/m³) at pressure (MPa), temperature (K), and mass fraction of water, by Newton's
     * method from the ideal-gas density.
     *
     * @throws ConvergenceException
     */
    private static function density(float $pressure, float $temperature, float $water): float
    {
        $target = 1e6 * $pressure;
        $moles = $water / Constants::MOLAR_MASS_WATER + (1.0 - $water) / Constants::MOLAR_MASS_AIR;
        $density = $target / ($moles * Constants::MOLAR_GAS_CONSTANT * $temperature);
        $previousStep = INF;

        for ($iteration = 0; $iteration < self::MAXIMUM_ITERATIONS; $iteration++) {
            $helmholtz = self::helmholtz($water, $temperature, $density);
            $slope = $density * (2.0 * $helmholtz->fD + $density * $helmholtz->fDD);

            if (! ($slope > 0.0)) {
                break;
            }

            $step = ($target - $density * $density * $helmholtz->fD) / $slope;
            $density += max(min($step, $density), -0.5 * $density);
            $relativeStep = abs($step) / $density;

            // Round-off limits the last step, so stop once a small step no longer shrinks.
            if ($relativeStep < 1e-15 || ($relativeStep < 1e-10 && $relativeStep >= $previousStep)) {
                return $density;
            }

            $previousStep = $relativeStep;
        }

        throw new ConvergenceException("No humid-air density found at {$pressure} MPa and {$temperature} K.");
    }
}
