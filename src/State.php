<?php

namespace HumidAir;

use HumidAir\Equations\Saturation;
use HumidAir\Exceptions\ConvergenceException;
use HumidAir\Exceptions\OutOfRangeException;
use HumidAir\Support\Psychrometrics;

/**
 * A state of humid air.
 *
 * Units: pressures MPa, temperatures K, density kg/m³, specific volume m³/kg, energies kJ/kg,
 * entropy and heat capacities kJ/(kg·K), speed of sound m/s, isothermal compressibility 1/MPa,
 * isobaric expansivity 1/K.
 *
 * The specific properties are per kilogram of humid air. Psychrometric charts give them per
 * kilogram of dry air; for those, see enthalpyPerDryAir(), entropyPerDryAir(), and
 * volumePerDryAir(), which are infinite for pure water vapor. The enthalpy and entropy of dry air are zero at 273.15 K and 0.101325 MPa,
 * and those of water are zero for the liquid at its triple point (the enthalpy almost exactly).
 */
final readonly class State
{
    public float $specificVolume;

    /** Mass of dry air per mass of humid air. */
    public float $airMassFraction;

    /** Mass of water per mass of dry air; infinite for pure water vapor. */
    public float $humidityRatio;

    /** Moles of water per mole of humid air. */
    public float $waterMoleFraction;

    /** Mole fraction of water times the pressure. */
    public float $waterPartialPressure;

    /**
     * @internal States come from HumidAir; constructing one directly is not part of the public API.
     *
     * @param  float|null  $waterChemicalPotential  chemical potential of water (kJ/kg), null for dry air
     */
    public function __construct(
        public float $pressure,
        public float $temperature,
        public float $density,
        public float $waterMassFraction,
        public float $specificInternalEnergy,
        public float $specificEnthalpy,
        public float $specificEntropy,
        public float $isobaricHeatCapacity,
        public float $isochoricHeatCapacity,
        public float $speedOfSound,
        public float $isothermalCompressibility,
        public float $isobaricExpansivity,
        public ?float $waterChemicalPotential,
    ) {
        $this->specificVolume = 1.0 / $density;
        $this->airMassFraction = 1.0 - $waterMassFraction;
        $this->humidityRatio = $this->airMassFraction > 0.0 ? $waterMassFraction / $this->airMassFraction : INF;
        $water = $waterMassFraction / Constants::MOLAR_MASS_WATER;
        $this->waterMoleFraction = $water / ($water + $this->airMassFraction / Constants::MOLAR_MASS_AIR);
        $this->waterPartialPressure = $this->waterMoleFraction * $pressure;
    }

    /**
     * The specific Gibbs free energy g = h − Ts, kJ/kg.
     */
    public function specificGibbsEnergy(): float
    {
        return $this->specificEnthalpy - $this->temperature * $this->specificEntropy;
    }

    /**
     * The enthalpy per kilogram of dry air, kJ/kg.
     */
    public function enthalpyPerDryAir(): float
    {
        return fdiv($this->specificEnthalpy, $this->airMassFraction);
    }

    /**
     * The entropy per kilogram of dry air, kJ/(kg·K).
     */
    public function entropyPerDryAir(): float
    {
        return fdiv($this->specificEntropy, $this->airMassFraction);
    }

    /**
     * The volume per kilogram of dry air, m³/kg.
     */
    public function volumePerDryAir(): float
    {
        return fdiv($this->specificVolume, $this->airMassFraction);
    }

    /**
     * The relative humidity, 0 to 1: the mole fraction of water over that in saturated air at the
     * same pressure and temperature, G8-10 Eq. (T67).
     *
     * Saturation is with respect to ice below the freezing point. Where the vapor pressure of
     * water exceeds the pressure, as above 100 °C at atmospheric pressure, air cannot be saturated;
     * there it is the partial pressure of water over that vapor pressure, which continues the
     * definition smoothly and stays below 1.
     *
     * @throws ConvergenceException
     */
    public function relativeHumidity(): float
    {
        return min($this->waterMoleFraction / Saturation::referenceMoleFraction($this->pressure, $this->temperature), 1.0);
    }

    /**
     * The dew point, or frost point below freezing, K: the temperature at which the air becomes
     * saturated when it is cooled at constant pressure.
     *
     * @throws OutOfRangeException for dry air, or when it is below 193 K
     * @throws ConvergenceException
     */
    public function dewPointTemperature(): float
    {
        return Psychrometrics::dewPoint($this);
    }

    /**
     * The thermodynamic wet-bulb temperature, K: the temperature of adiabatic saturation at
     * constant pressure with liquid water, or ice below freezing, at that same temperature.
     *
     * @throws OutOfRangeException when it is below 193 K
     * @throws ConvergenceException
     */
    public function wetBulbTemperature(): float
    {
        return Psychrometrics::wetBulb($this);
    }
}
