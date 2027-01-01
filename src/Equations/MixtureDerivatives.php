<?php

namespace HumidAir\Equations;

/**
 * A specific Helmholtz energy f(A, T, ρ) of humid air, or its air-water part, and its derivatives
 * by the mass fraction of dry air A, temperature T, and density ρ (D), in J, kg, m³, and K.
 *
 * @internal Not part of the public API; it may change in any release.
 */
final readonly class MixtureDerivatives
{
    public function __construct(
        public float $f,
        public float $fA,
        public float $fT,
        public float $fD,
        public float $fAA,
        public float $fAT,
        public float $fAD,
        public float $fTT,
        public float $fTD,
        public float $fDD,
    ) {}
}
