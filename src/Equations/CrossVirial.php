<?php

namespace HumidAir\Equations;

use HumidAir\Constants;

/**
 * The air-water interaction part of the Helmholtz energy, G8-10 Eqs. (8) to (11) and Tables 4, 10,
 * and 11.
 *
 * @internal Not part of the public API; it may change in any release.
 */
final class CrossVirial
{
    /** @var list<float> Table 4, a₀ to a₄ */
    private const array A = [0.482737e-3, 0.105678e-2, -0.656394e-2, 0.294442e-1, -0.319317e-1];

    /** @var list<float> Table 4, b₀ to b₃ */
    private const array B = [-0.10728876e2, 0.34780200e2, -0.38338300e2, 0.33406000e2];

    /** @var list<array{float, float}> Table 4, [cᵢ, dᵢ] */
    private const array C = [[0.665687e2, -0.237], [-0.238834e3, -1.048], [-0.176755e3, -3.183]];

    /**
     * At mass fractions of dry air and water, temperature (K), and density of humid air (kg/m³).
     */
    public static function helmholtz(float $air, float $water, float $temperature, float $density): MixtureDerivatives
    {
        [$b, $bT, $bTT] = self::airWater($temperature);
        [$caaw, $caawT, $caawTT] = self::airAirWater($temperature);
        [$caww, $cawwT, $cawwTT] = self::airWaterWater($temperature);

        // C with the molar mass each term of Table 10 divides it by.
        $c1 = $caaw / Constants::MOLAR_MASS_AIR;
        $c1T = $caawT / Constants::MOLAR_MASS_AIR;
        $c1TT = $caawTT / Constants::MOLAR_MASS_AIR;
        $c2 = $caww / Constants::MOLAR_MASS_WATER;
        $c2T = $cawwT / Constants::MOLAR_MASS_WATER;
        $c2TT = $cawwTT / Constants::MOLAR_MASS_WATER;

        $gas = Constants::MOLAR_GAS_CONSTANT / (Constants::MOLAR_MASS_AIR * Constants::MOLAR_MASS_WATER);
        $gasT = $gas * $temperature;
        $product = $air * $water;
        $airSlope = $air * (2.0 - 3.0 * $air);
        $waterSlope = $water * (1.0 - 3.0 * $air);

        return new MixtureDerivatives(
            f: 2.0 * $product * $density * $gasT * ($b + 0.75 * $density * ($air * $c1 + $water * $c2)),
            fA: 2.0 * $density * $gasT * (($water - $air) * $b + 0.75 * $density * ($airSlope * $c1 + $waterSlope * $c2)),
            fT: 2.0 * $product * $density * $gas * ($b + $temperature * $bT
                + 0.75 * $density * ($air * ($c1 + $temperature * $c1T) + $water * ($c2 + $temperature * $c2T))),
            fD: $product * $gasT * (2.0 * $b + 3.0 * $density * ($air * $c1 + $water * $c2)),
            fAA: $density * $gasT * (-4.0 * $b + 3.0 * $density * ((1.0 - 3.0 * $air) * $c1 - (2.0 - 3.0 * $air) * $c2)),
            fAT: 2.0 * $density * $gas * (($water - $air) * ($b + $temperature * $bT)
                + 0.75 * $density * ($airSlope * ($c1 + $temperature * $c1T) + $waterSlope * ($c2 + $temperature * $c2T))),
            fAD: 2.0 * $gasT * (($water - $air) * $b + 1.5 * $density * ($airSlope * $c1 + $waterSlope * $c2)),
            fTT: 2.0 * $product * $density * $gas * (2.0 * $bT + $temperature * $bTT
                + 0.75 * $density * ($air * (2.0 * $c1T + $temperature * $c1TT) + $water * (2.0 * $c2T + $temperature * $c2TT))),
            fTD: 2.0 * $product * $gas * ($b + $temperature * $bT
                + 1.5 * $density * ($air * ($c1 + $temperature * $c1T) + $water * ($c2 + $temperature * $c2T))),
            fDD: 3.0 * $product * $gasT * ($air * $c1 + $water * $c2),
        );
    }

    /**
     * The second cross-virial coefficient B^AW (m³/mol) and its first and second temperature
     * derivatives.
     *
     * @return array{float, float, float}
     */
    public static function airWater(float $temperature): array
    {
        $reduced = $temperature / 100.0;
        $value = $slope = $curvature = 0.0;

        foreach (self::C as [$c, $d]) {
            $term = 1e-6 * $c * $reduced ** $d;
            $value += $term;
            $slope += $term * $d / $temperature;
            $curvature += $term * $d * ($d - 1.0) / ($temperature * $temperature);
        }

        return [$value, $slope, $curvature];
    }

    /**
     * The third cross-virial coefficient C^AAW (m⁶/mol²) and its first and second temperature
     * derivatives.
     *
     * @return array{float, float, float}
     */
    public static function airAirWater(float $temperature): array
    {
        [$value, $slope, $curvature] = self::inversePowers(self::A, $temperature);

        return [1e-6 * $value, 1e-6 * $slope, 1e-6 * $curvature];
    }

    /**
     * The third cross-virial coefficient C^AWW (m⁶/mol²) and its first and second temperature
     * derivatives.
     *
     * @return array{float, float, float}
     */
    public static function airWaterWater(float $temperature): array
    {
        [$exponent, $slope, $curvature] = self::inversePowers(self::B, $temperature);
        $value = -1e-6 * exp($exponent);

        return [$value, $value * $slope, $value * ($curvature + $slope * $slope)];
    }

    /**
     * Σ kᵢ (T / 100 K)⁻ⁱ and its first and second temperature derivatives.
     *
     * @param  list<float>  $coefficients
     * @return array{float, float, float}
     */
    private static function inversePowers(array $coefficients, float $temperature): array
    {
        $value = $slope = $curvature = 0.0;

        foreach ($coefficients as $i => $coefficient) {
            $term = $coefficient * ($temperature / 100.0) ** -$i;
            $value += $term;
            $slope -= $i * $term / $temperature;
            $curvature += $i * ($i + 1) * $term / ($temperature * $temperature);
        }

        return [$value, $slope, $curvature];
    }
}
