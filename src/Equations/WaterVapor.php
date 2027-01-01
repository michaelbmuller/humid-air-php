<?php

namespace HumidAir\Equations;

use Iapws95\Water;

/**
 * The Helmholtz energy of water vapor, G8-10 Eq. (2) and Table 7, from IAPWS-95.
 *
 * @internal Not part of the public API; it may change in any release.
 */
final class WaterVapor
{
    /**
     * At temperature (K) and density of water vapor (kg/m³).
     */
    public static function helmholtz(float $temperature, float $density): HelmholtzDerivatives
    {
        $state = Water::singlePhaseFromTemperatureAndDensity($temperature, $density);

        if ($state->isothermalCompressibility === null || $state->isobaricExpansivity === null || $state->isochoricHeatCapacity === null) {
            throw new \LogicException('IAPWS-95 vapor below 473 K is never at the critical point.');
        }

        $pressure = 1e6 * $state->pressure;
        $compressibility = 1e-6 * $state->isothermalCompressibility;

        return new HelmholtzDerivatives(
            f: 1000.0 * $state->specificHelmholtzEnergy(),
            fT: -1000.0 * $state->specificEntropy,
            fD: $pressure / ($density * $density),
            fTT: -1000.0 * $state->isochoricHeatCapacity / $temperature,
            fTD: $state->isobaricExpansivity / ($density * $density * $compressibility),
            fDD: (1.0 / $compressibility - 2.0 * $pressure) / $density ** 3,
        );
    }
}
