<?php

namespace HumidAir\Equations;

/**
 * A specific Helmholtz energy f(T, ρ) of one component and its derivatives, in J, kg, m³, and K.
 *
 * @internal Not part of the public API; it may change in any release.
 */
final readonly class HelmholtzDerivatives
{
    public function __construct(
        public float $f,
        public float $fT,
        public float $fD,
        public float $fTT,
        public float $fTD,
        public float $fDD,
    ) {}
}
