<?php

namespace HumidAir\Tests;

use HumidAir\Equations\CrossVirial;
use HumidAir\Equations\DryAir;
use HumidAir\Equations\EquationOfState;
use HumidAir\Equations\Ice;
use HumidAir\Equations\WaterVapor;
use HumidAir\HumidAir;
use PHPUnit\Framework\Attributes\DataProvider;
use PHPUnit\Framework\TestCase;

/**
 * Computer-program verification values from the IAPWS guideline and releases.
 */
class VerificationTest extends TestCase
{
    /** The tables give nine significant digits, of inputs that are rounded to nine as well. */
    private const float RELATIVE_TOLERANCE = 2e-8;

    private const array DERIVATIVES = ['f', 'fA', 'fT', 'fD', 'fAA', 'fAT', 'fAD', 'fTT', 'fTD', 'fDD'];

    /**
     * G8-10 Table 13.
     *
     * @param  list<float>  $expected
     */
    #[DataProvider('helmholtzValues')]
    public function test_helmholtz_function(float $air, float $temperature, float $density, float $pressure, array $expected): void
    {
        $helmholtz = EquationOfState::helmholtz(1.0 - $air, $temperature, $density);

        foreach (self::DERIVATIVES as $i => $name) {
            $this->assertClose($expected[$i], $helmholtz->{$name}, $name);
        }

        $this->assertClose($pressure, $density * $density * $helmholtz->fD, 'p');
    }

    /**
     * @return iterable<string, array{float, float, float, float, list<float>}>
     */
    public static function helmholtzValues(): iterable
    {
        yield '200 K' => [0.892247719, 200.0, 0.163479657e-4, 0.999999998, [
            -0.682093392e6, -0.572680404e6, -0.405317966e4, 0.374173101e10, 0.920967684e6,
            0.915653743e4, -0.213442099e10, -0.394011921e1, 0.187087034e8, -0.228880603e15,
        ]];
        yield '300 K' => [0.977605798, 300.0, 0.114614216e1, 0.1e6, [
            -0.927718178e5, -0.263453864e3, -0.296711481e3, 0.761242496e5, 0.624886233e7,
            0.822733446e4, -0.450004399e5, -0.244742952e1, 0.254456302e3, -0.664465525e5,
        ]];
        yield '400 K' => [0.825565291, 400.0, 0.793354063e1, 0.1e7, [
            0.240345570e5, 0.311096733e6, -0.106891931e4, 0.158878781e5, 0.113786423e7,
            0.702631471e4, -0.727972651e4, -0.222449294e1, 0.414350772e2, -0.201886184e4,
        ]];
    }

    /** G8-10 Table 13, from the pressure and temperature alone. */
    #[DataProvider('saturatedStates')]
    public function test_saturated_air(
        float $pressure, float $temperature, float $air, float $density, float $enthalpy, float $gibbs,
        float $entropy, float $chemicalPotential, float $heatCapacity, float $speedOfSound,
    ): void {
        $state = HumidAir::saturated($pressure, $temperature);

        $this->assertClose($air, $state->airMassFraction, 'A');
        $this->assertClose($density, $state->density, 'density');
        $this->assertClose($enthalpy, 1000.0 * $state->specificEnthalpy, 'h');
        // The table evaluates it at the rounded density, which moves it by up to 4e-4 J/kg.
        $this->assertEqualsWithDelta($gibbs, 1000.0 * $state->specificGibbsEnergy(), max(4e-4, abs($gibbs) * self::RELATIVE_TOLERANCE), 'g');
        $this->assertClose($entropy, 1000.0 * $state->specificEntropy, 's');
        // Rounding of A in the table moves it by up to 5e-10 A ∂²f/∂A², 3e-3 J/kg at 300 K.
        $this->assertEqualsWithDelta($chemicalPotential, 1000.0 * (float) $state->waterChemicalPotential, 3e-3, 'chemical potential');
        $this->assertClose($heatCapacity, 1000.0 * $state->isobaricHeatCapacity, 'cp');
        $this->assertClose($speedOfSound, $state->speedOfSound, 'w');
    }

    /**
     * @return iterable<string, list<float>>
     */
    public static function saturatedStates(): iterable
    {
        yield '200 K, over ice' => [1e-6, 200.0, 0.892247719, 0.163479657e-4, 0.189712231e6, -0.620923701e6, 0.405317966e4, -0.109950917e6, 0.109387397e4, 0.291394959e3];
        yield '300 K' => [0.1, 300.0, 0.977605798, 0.114614216e1, 0.834908383e5, -0.552260595e4, 0.296711481e3, -0.526505193e4, 0.102681324e4, 0.349234196e3];
        yield '400 K' => [1.0, 400.0, 0.825565291, 0.793354063e1, 0.577649408e6, 0.150081684e6, 0.106891931e4, -0.106748981e6, 0.123552454e4, 0.416656820e3];
    }

    /**
     * G8-10 Table 14.
     *
     * @param  list<float>  $air  f and its derivatives by T, ρ, TT, Tρ, and ρρ
     * @param  list<float>  $vapor
     */
    #[DataProvider('partValues')]
    public function test_dry_air_and_water_vapor_parts(float $temperature, float $airDensity, array $air, float $vaporDensity, array $vapor): void
    {
        foreach ([[DryAir::helmholtz($temperature, $airDensity), $air], [WaterVapor::helmholtz($temperature, $vaporDensity), $vapor]] as [$actual, $expected]) {
            foreach (['f', 'fT', 'fD', 'fTT', 'fTD', 'fDD'] as $i => $name) {
                $this->assertClose($expected[$i], $actual->{$name}, $name);
            }
        }
    }

    /**
     * @return iterable<string, array{float, float, list<float>, float, list<float>}>
     */
    public static function partValues(): iterable
    {
        yield '200 K' => [
            200.0,
            0.145864351e-4, [-0.740041144e6, -0.304774177e4, 0.393583654e10, -0.357677878e1, 0.196791837e8, -0.269828549e15],
            0.176153059e-5, [-0.202254351e6, -0.123787544e5, 0.523995674e11, -0.694877601e1, 0.262001885e9, -0.297466671e17],
        ];
        yield '300 K' => [
            300.0,
            0.112047522e1, [-0.916103453e5, -0.108476220e3, 0.768326795e5, -0.239319940e1, 0.256683306e3, -0.685917373e5],
            0.256669391e-1, [-0.143157426e6, -0.851598213e4, 0.538480619e7, -0.480817011e1, 0.181489502e5, -0.210184992e9],
        ];
        yield '400 K' => [
            400.0,
            0.654965578e1, [0.895561286e5, 0.193271394e3, 0.175560114e5, -0.181809877e1, 0.442769673e2, -0.267635928e4],
            0.138388485e1, [-0.285137534e6, -0.705288048e4, 0.129645039e6, -0.411710659e1, 0.361784086e3, -0.965539462e5],
        ];
    }

    /**
     * G8-10 Table 15.
     *
     * @param  list<float>  $expected
     * @param  list<float>  $airWater  the coefficient and its first and second derivatives
     * @param  list<float>  $airAirWater
     * @param  list<float>  $airWaterWater
     */
    #[DataProvider('crossVirialValues')]
    public function test_cross_virial_part(
        float $air, float $temperature, float $density, array $expected, array $airWater, array $airAirWater, array $airWaterWater,
    ): void {
        $mix = CrossVirial::helmholtz($air, 1.0 - $air, $temperature, $density);

        foreach (self::DERIVATIVES as $i => $name) {
            $this->assertClose($expected[$i], $mix->{$name}, $name);
        }

        foreach ([0, 1, 2] as $order) {
            $this->assertClose($airWater[$order], CrossVirial::airWater($temperature)[$order], "BAW {$order}");
            $this->assertClose($airAirWater[$order], CrossVirial::airAirWater($temperature)[$order], "CAAW {$order}");
            $this->assertClose($airWaterWater[$order], CrossVirial::airWaterWater($temperature)[$order], "CAWW {$order}");
        }
    }

    /**
     * @return iterable<string, array{float, float, float, list<float>, list<float>, list<float>, list<float>}>
     */
    public static function crossVirialValues(): iterable
    {
        yield '200 K' => [
            0.892247719, 200.0, 0.163479657e-4,
            [-0.786231899e-3, 0.641550398e-2, 0.456438658e-5, -0.480937188e2, 0.163552956e-1, -0.372455576e-4, 0.392437132e3, -0.378875706e-7, 0.279209778, -0.192042557e2],
            [-0.784874278e-4, 0.848076624e-6, -0.122622146e-7],
            [0.105493575e-8, -0.152535000e-11, -0.113436375e-12],
            [-0.349872634e-5, 0.188025052e-6, -0.124996856e-7],
        ];
        yield '300 K' => [
            0.977605798, 300.0, 0.114614216e1,
            [-0.711677596e1, 0.311844020e3, 0.441247962e-1, -0.623030392e1, 0.534234669e3, -0.195073372e1, 0.274155508e3, -0.148783177e-3, 0.390012443e-1, -0.365975429e-1],
            [-0.295672747e-4, 0.280097360e-6, -0.242599241e-8],
            [0.801977741e-9, -0.196103457e-11, 0.170055638e-13],
            [-0.115552784e-6, 0.261363278e-8, -0.751334582e-10],
        ];
        yield '400 K' => [
            0.825565291, 400.0, 0.793354063e1,
            [-0.161991543e3, 0.831044354e3, 0.178968942e1, -0.223330257e2, 0.135814949e4, -0.916854756e1, 0.125834930e3, -0.536741578e-2, 0.249580143, -0.482623664],
            [-0.100804610e-4, 0.135021228e-6, -0.839901729e-9],
            [0.672018172e-9, -0.812416406e-12, 0.683147461e-14],
            [-0.200806021e-7, 0.274535403e-9, -0.491763910e-11],
        ];
    }

    /** IAPWS R10-06(2009) Table 6. */
    public function test_ice(): void
    {
        foreach ([
            [611.657, 273.16, 0.611784135, -0.333444253966e6, 0.916709492200e3],
            [101325.0, 273.152519, 0.10134274069e3, -0.333354873637e6, 0.916721463419e3],
            [1e8, 100.0, -0.222296513088e6, -0.483491635676e6, 0.941678203297e3],
        ] as [$pressure, $temperature, $gibbs, $enthalpy, $density]) {
            $ice = Ice::properties($pressure, $temperature);

            $this->assertEqualsWithDelta($gibbs, $ice[0], 1e-6);
            $this->assertEqualsWithDelta($enthalpy, $ice[1], 1e-5);
            $this->assertEqualsWithDelta($density, $ice[2], 1e-8);
        }
    }

    private function assertClose(float $expected, mixed $actual, string $name): void
    {
        $this->assertIsFloat($actual, $name);
        $this->assertEqualsWithDelta($expected, $actual, abs($expected) * self::RELATIVE_TOLERANCE, $name);
    }
}
