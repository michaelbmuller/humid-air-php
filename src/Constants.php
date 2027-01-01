<?php

namespace HumidAir;

/**
 * Constants of IAPWS G8-10 (Table 1) and its range of validity.
 */
final class Constants
{
    /** Molar gas constant, J/(mol·K). */
    public const float MOLAR_GAS_CONSTANT = 8.314472;

    /** Molar mass of dry air, kg/mol. */
    public const float MOLAR_MASS_AIR = 0.02896546;

    /** Molar mass of water, kg/mol. */
    public const float MOLAR_MASS_WATER = 0.018015268;

    /** Lowest temperature, K. */
    public const float MINIMUM_TEMPERATURE = 193.0;

    /** Highest temperature, K. */
    public const float MAXIMUM_TEMPERATURE = 473.0;

    /** Lowest pressure accepted, MPa. The equation extends to zero pressure. */
    public const float MINIMUM_PRESSURE = 1e-9;

    /** Highest pressure, MPa. */
    public const float MAXIMUM_PRESSURE = 5.0;
}
