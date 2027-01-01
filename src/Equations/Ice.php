<?php

namespace HumidAir\Equations;

/**
 * The Gibbs energy of ice Ih, IAPWS R10-06(2009) Eq. (1) and Tables 1, 2, and 4, with the
 * IAPWS-95 reference state.
 *
 * @internal Not part of the public API; it may change in any release.
 */
final class Ice
{
    private const float TRIPLE_POINT_TEMPERATURE = 273.16;

    private const float TRIPLE_POINT_PRESSURE = 611.657;

    private const float NORMAL_PRESSURE = 101325.0;

    /** @var list<float> g₀₀ to g₀₄, J/kg */
    private const array G0 = [
        -0.632020233335886e6,
        0.655022213658955,
        -0.189369929326131e-7,
        0.339746123271053e-14,
        -0.556464869058991e-21,
    ];

    /** s₀ for the IAPWS-95 reference state, J/(kg·K). */
    private const float S0 = -0.332733756492168e4;

    /** @var array{float, float} t₁ */
    private const array T1 = [0.368017112855051e-1, 0.510878114959572e-1];

    /** @var array{float, float} r₁, J/(kg·K) */
    private const array R1 = [0.447050716285388e2, 0.656876847463481e2];

    /** @var array{float, float} t₂ */
    private const array T2 = [0.337315741065416, 0.335449415919309];

    /** @var list<array{float, float}> r₂₀ to r₂₂, J/(kg·K) */
    private const array R2 = [
        [-0.725974574329220e2, -0.781008427112870e2],
        [-0.557107698030123e-4, 0.464578634580806e-4],
        [0.234801409215913e-10, -0.285651142904972e-10],
    ];

    /**
     * Specific Gibbs energy (J/kg), specific enthalpy (J/kg), and density (kg/m³) at pressure (Pa)
     * and temperature (K).
     *
     * @return array{float, float, float}
     */
    public static function properties(float $pressure, float $temperature): array
    {
        $tau = $temperature / self::TRIPLE_POINT_TEMPERATURE;
        $offset = ($pressure - self::NORMAL_PRESSURE) / self::TRIPLE_POINT_PRESSURE;

        $g0 = $g0Slope = 0.0;

        foreach (self::G0 as $k => $coefficient) {
            $g0 += $coefficient * $offset ** $k;
            $g0Slope += $k > 0 ? $coefficient * $k * $offset ** ($k - 1) / self::TRIPLE_POINT_PRESSURE : 0.0;
        }

        $r2 = $r2Slope = [0.0, 0.0];

        foreach (self::R2 as $k => $coefficient) {
            foreach ([0, 1] as $part) {
                $r2[$part] += $coefficient[$part] * $offset ** $k;
                $r2Slope[$part] += $k > 0 ? $coefficient[$part] * $k * $offset ** ($k - 1) / self::TRIPLE_POINT_PRESSURE : 0.0;
            }
        }

        [$bracket1, $slope1] = self::brackets(self::T1, $tau);
        [$bracket2, $slope2] = self::brackets(self::T2, $tau);

        $gibbs = $g0 - self::S0 * $temperature
            + self::TRIPLE_POINT_TEMPERATURE * (self::realProduct(self::R1, $bracket1) + self::realProduct($r2, $bracket2));
        $temperatureSlope = -self::S0 + self::realProduct(self::R1, $slope1) + self::realProduct($r2, $slope2);
        $volume = $g0Slope + self::TRIPLE_POINT_TEMPERATURE * self::realProduct($r2Slope, $bracket2);

        return [$gibbs, $gibbs - $temperature * $temperatureSlope, 1.0 / $volume];
    }

    /**
     * The bracket of Eq. (1) and its τ derivative, as complex numbers.
     *
     * @param  array{float, float}  $t
     * @return array{array{float, float}, array{float, float}}
     */
    private static function brackets(array $t, float $tau): array
    {
        $minus = [$t[0] - $tau, $t[1]];
        $plus = [$t[0] + $tau, $t[1]];
        $logMinus = self::log($minus);
        $logPlus = self::log($plus);
        $first = self::product($minus, $logMinus);
        $second = self::product($plus, $logPlus);
        $third = self::product($t, self::log($t));
        $norm = $t[0] * $t[0] + $t[1] * $t[1];
        $inverse = [$t[0] / $norm, -$t[1] / $norm];

        return [
            [
                $first[0] + $second[0] - 2.0 * $third[0] - $tau * $tau * $inverse[0],
                $first[1] + $second[1] - 2.0 * $third[1] - $tau * $tau * $inverse[1],
            ],
            [
                $logPlus[0] - $logMinus[0] - 2.0 * $tau * $inverse[0],
                $logPlus[1] - $logMinus[1] - 2.0 * $tau * $inverse[1],
            ],
        ];
    }

    /**
     * @param  array{float, float}  $z
     * @return array{float, float}
     */
    private static function log(array $z): array
    {
        return [0.5 * log($z[0] * $z[0] + $z[1] * $z[1]), atan2($z[1], $z[0])];
    }

    /**
     * @param  array{float, float}  $a
     * @param  array{float, float}  $b
     * @return array{float, float}
     */
    private static function product(array $a, array $b): array
    {
        return [$a[0] * $b[0] - $a[1] * $b[1], $a[0] * $b[1] + $a[1] * $b[0]];
    }

    /**
     * @param  array{float, float}  $a
     * @param  array{float, float}  $b
     */
    private static function realProduct(array $a, array $b): float
    {
        return $a[0] * $b[0] - $a[1] * $b[1];
    }
}
