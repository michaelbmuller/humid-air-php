<?php

namespace HumidAir\Equations;

use HumidAir\Constants;

/**
 * The Helmholtz energy of dry air, G8-10 Eqs. (3) to (5) and Tables 2, 3, 8, and 9, from
 * Lemmon et al., J. Phys. Chem. Ref. Data 29, 331 (2000).
 *
 * @internal Not part of the public API; it may change in any release.
 */
final class DryAir
{
    /** Molar gas constant used by Lemmon et al., J/(mol·K). */
    private const float MOLAR_GAS_CONSTANT = 8.31451;

    private const float REDUCING_TEMPERATURE = 132.6312;

    /** Reducing density, mol/m³. */
    private const float REDUCING_MOLAR_DENSITY = 10447.7;

    /** @var list<float> Table 2, i = 1 to 5, the coefficients of τ^(i − 4) */
    private const array IDEAL_POWERS = [
        0.6057194e-7,
        -0.210274769e-4,
        -0.158860716e-3,
        0.974502517439480e1,
        0.100986147428912e2,
    ];

    private const float N6 = -0.19536342e-3;

    private const float N7 = 0.24908880320e1;

    private const float N8 = 0.791309509;

    private const float N9 = 0.212236768;

    private const float N10 = -0.197938904;

    private const float N11 = 0.2536365e2;

    private const float N12 = 0.1690741e2;

    private const float N13 = 0.8731279e2;

    /** @var list<array{int, float, int, float}> Table 3: [i, j, l, n] */
    private const array RESIDUAL_TERMS = [
        [1, 0.0, 0, 0.118160747229],
        [1, 0.33, 0, 0.713116392079],
        [1, 1.01, 0, -0.161824192067e1],
        [2, 0.0, 0, 0.714140178971e-1],
        [3, 0.0, 0, -0.865421396646e-1],
        [3, 0.15, 0, 0.134211176704],
        [4, 0.0, 0, 0.112626704218e-1],
        [4, 0.2, 0, -0.420533228842e-1],
        [4, 0.35, 0, 0.349008431982e-1],
        [6, 1.35, 0, 0.164957183186e-3],
        [1, 1.6, 1, -0.101365037912],
        [3, 0.8, 1, -0.173813690970],
        [5, 0.95, 1, -0.472103183731e-1],
        [6, 1.25, 1, -0.122523554253e-1],
        [1, 3.6, 2, -0.146629609713],
        [3, 6.0, 2, -0.316055879821e-1],
        [11, 3.25, 2, 0.233594806142e-3],
        [1, 3.5, 3, 0.148287891978e-1],
        [3, 15.0, 3, -0.938782884667e-2],
    ];

    /**
     * At temperature (K) and density of dry air (kg/m³).
     */
    public static function helmholtz(float $temperature, float $density): HelmholtzDerivatives
    {
        $reducingDensity = self::REDUCING_MOLAR_DENSITY * Constants::MOLAR_MASS_AIR;
        $tau = self::REDUCING_TEMPERATURE / $temperature;
        $delta = $density / $reducingDensity;

        $exp11 = exp(-self::N11 * $tau);
        $exp12 = exp(-self::N12 * $tau);
        $exp13 = 2.0 / 3.0 * exp(-self::N13 * $tau);

        // ln(2/3 + exp(n₁₃τ)) is written as n₁₃τ + ln(1 + 2/3 exp(−n₁₃τ)), which cannot overflow.
        $alpha = log($delta) + self::N6 * $tau ** 1.5 + self::N7 * log($tau)
            + self::N8 * log(1.0 - $exp11) + self::N9 * log(1.0 - $exp12)
            + self::N10 * (self::N13 * $tau + log(1.0 + $exp13));
        $alphaTau = 1.5 * self::N6 * $tau ** 0.5 + self::N7 / $tau
            + self::N8 * self::N11 * $exp11 / (1.0 - $exp11)
            + self::N9 * self::N12 * $exp12 / (1.0 - $exp12)
            + self::N10 * self::N13 / (1.0 + $exp13);
        $alphaTauTau = 0.75 * self::N6 * $tau ** -0.5 - self::N7 / ($tau * $tau)
            - self::N8 * self::N11 ** 2 * $exp11 / (1.0 - $exp11) ** 2
            - self::N9 * self::N12 ** 2 * $exp12 / (1.0 - $exp12) ** 2
            + self::N10 * self::N13 ** 2 * $exp13 / (1.0 + $exp13) ** 2;
        $alphaDelta = 1.0 / $delta;
        $alphaDeltaDelta = -1.0 / ($delta * $delta);
        $alphaTauDelta = 0.0;

        foreach (self::IDEAL_POWERS as $index => $n) {
            $power = $index - 3;
            $alpha += $n * $tau ** $power;
            $alphaTau += $power * $n * $tau ** ($power - 1);
            $alphaTauTau += $power * ($power - 1) * $n * $tau ** ($power - 2);
        }

        foreach (self::RESIDUAL_TERMS as [$i, $j, $l, $n]) {
            $deltaL = $l > 0 ? $delta ** $l : 0.0;
            $factor = $n * $tau ** $j * ($l > 0 ? exp(-$deltaL) : 1.0);
            $value = $factor * $delta ** $i;
            $order = $i - $l * $deltaL;
            $deltaSlope = $factor * $delta ** ($i - 1) * $order;

            $alpha += $value;
            $alphaTau += $value * $j / $tau;
            $alphaTauTau += $value * $j * ($j - 1.0) / ($tau * $tau);
            $alphaDelta += $deltaSlope;
            $alphaDeltaDelta += $factor * $delta ** ($i - 2) * ($i * ($i - 1) + $l * $deltaL * ($l * $deltaL - 2 * $i + 1 - $l));
            $alphaTauDelta += $deltaSlope * $j / $tau;
        }

        $gasConstant = self::MOLAR_GAS_CONSTANT / Constants::MOLAR_MASS_AIR;

        return new HelmholtzDerivatives(
            f: $gasConstant * $temperature * $alpha,
            fT: $gasConstant * ($alpha - $tau * $alphaTau),
            fD: $gasConstant * $temperature / $reducingDensity * $alphaDelta,
            fTT: $gasConstant * $tau * $tau / $temperature * $alphaTauTau,
            fTD: $gasConstant / $reducingDensity * ($alphaDelta - $tau * $alphaTauDelta),
            fDD: $gasConstant * $temperature / ($reducingDensity * $reducingDensity) * $alphaDeltaDelta,
        );
    }
}
