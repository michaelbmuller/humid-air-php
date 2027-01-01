<?php

namespace HumidAir\Tests;

use Closure;
use HumidAir\Equations\EquationOfState;
use HumidAir\Equations\Saturation;
use HumidAir\Exceptions\ExceptionInterface;
use HumidAir\Exceptions\InvalidArgumentException;
use HumidAir\Exceptions\OutOfRangeException;
use HumidAir\HumidAir;
use HumidAir\State;
use Iapws95\Water;
use PHPUnit\Framework\Attributes\DataProvider;
use PHPUnit\Framework\TestCase;

class HumidAirTest extends TestCase
{
    private const float ATMOSPHERE = 0.101325;

    /** The enthalpy of dry air is zero at 273.15 K and 0.101325 MPa, as is its entropy. */
    public function test_dry_air(): void
    {
        $state = HumidAir::dry(self::ATMOSPHERE, 273.15);

        $this->assertEqualsWithDelta(0.0, $state->specificEnthalpy, 1e-6);
        $this->assertEqualsWithDelta(0.0, $state->specificEntropy, 1e-8);
        $this->assertSame(0.0, $state->humidityRatio);
        $this->assertSame(0.0, $state->relativeHumidity());
        $this->assertSame(1.0, $state->airMassFraction);
        $this->assertNull($state->waterChemicalPotential);
        $this->assertLessThan(273.15, $state->wetBulbTemperature());
        $this->assertThrows(OutOfRangeException::class, fn () => $state->dewPointTemperature());
    }

    /**
     * Each way to give the humidity gives the same state, which gives each of them back.
     */
    #[DataProvider('states')]
    public function test_round_trips(float $pressure, float $temperature, float $relativeHumidity): void
    {
        $state = HumidAir::fromRelativeHumidity($pressure, $temperature, $relativeHumidity);
        $this->assertEqualsWithDelta($relativeHumidity, $state->relativeHumidity(), 1e-9);

        $dewPoint = $state->dewPointTemperature();
        $wetBulb = $state->wetBulbTemperature();
        $this->assertLessThanOrEqual($wetBulb + 1e-6, $dewPoint);
        $this->assertLessThanOrEqual($temperature, $wetBulb);

        foreach ([
            HumidAir::fromHumidityRatio($pressure, $temperature, $state->humidityRatio),
            HumidAir::fromDewPoint($pressure, $temperature, $dewPoint),
            HumidAir::fromWetBulb($pressure, $temperature, $wetBulb),
        ] as $same) {
            $this->assertEqualsWithDelta(1.0, $same->waterMassFraction / $state->waterMassFraction, 1e-6);
            $this->assertEqualsWithDelta($state->specificEnthalpy, $same->specificEnthalpy, 1e-5);
        }
    }

    /**
     * @return iterable<string, array{float, float, float}>
     */
    public static function states(): iterable
    {
        yield 'room' => [self::ATMOSPHERE, 298.15, 0.5];
        yield 'saturated' => [self::ATMOSPHERE, 298.15, 1.0];
        yield 'freezer' => [self::ATMOSPHERE, 253.15, 0.7];
        yield 'frost point below freezing' => [self::ATMOSPHERE, 283.15, 0.3];
        yield 'high altitude' => [0.03, 230.0, 0.6];
        yield 'compressed' => [5.0, 320.0, 0.8];
        yield 'hot and compressed' => [5.0, 473.0, 0.9];
        yield 'drying oven, above the boiling point' => [self::ATMOSPHERE, 450.0, 0.05];
    }

    /**
     * Water in saturated air is in equilibrium with the condensed phase: ice below freezing, liquid
     * above it.
     */
    public function test_saturated_air_is_in_equilibrium(): void
    {
        foreach ([[self::ATMOSPHERE, 310.0], [5.0, 460.0], [1.0, 275.0]] as [$pressure, $temperature]) {
            $this->assertEqualsWithDelta(
                Water::fromPressureAndTemperature($pressure, $temperature)->specificGibbsEnergy(),
                (float) HumidAir::saturated($pressure, $temperature)->waterChemicalPotential,
                1e-8,
            );
        }

        // The sublimation pressure of IAPWS R14-08(2011) Table 3, a separate fit.
        $this->assertEqualsWithDelta(8.94735e-6, Saturation::vaporPressure(230.0), 1e-4 * 8.94735e-6);
    }

    public function test_dry_air_basis_and_composition(): void
    {
        $state = HumidAir::fromHumidityRatio(self::ATMOSPHERE, 300.0, 0.01);

        $this->assertEqualsWithDelta(1.01, $state->enthalpyPerDryAir() / $state->specificEnthalpy, 1e-12);
        $this->assertEqualsWithDelta(1.01, $state->entropyPerDryAir() / $state->specificEntropy, 1e-12);
        $this->assertEqualsWithDelta(1.01, $state->volumePerDryAir() / $state->specificVolume, 1e-12);
        $this->assertEqualsWithDelta(0.01, $state->humidityRatio, 1e-15);
        $this->assertEqualsWithDelta($state->pressure * $state->waterMoleFraction, $state->waterPartialPressure, 1e-15);
        $this->assertEqualsWithDelta($state->specificInternalEnergy + 1000.0 * $state->pressure * $state->specificVolume, $state->specificEnthalpy, 1e-9);
    }

    /** Derivative properties against finite differences of the others. */
    public function test_thermodynamic_consistency(): void
    {
        foreach ([[self::ATMOSPHERE, 300.0, 0.015], [4.0, 450.0, 0.1], [0.05, 220.0, 1e-5]] as [$pressure, $temperature, $ratio]) {
            $state = HumidAir::fromHumidityRatio($pressure, $temperature, $ratio);
            $warmer = HumidAir::fromHumidityRatio($pressure, $temperature + 0.01, $ratio);
            $colder = HumidAir::fromHumidityRatio($pressure, $temperature - 0.01, $ratio);
            $higher = HumidAir::fromHumidityRatio($pressure * 1.0001, $temperature, $ratio);
            $lower = HumidAir::fromHumidityRatio($pressure * 0.9999, $temperature, $ratio);

            $this->assertRatio($state->isobaricHeatCapacity, ($warmer->specificEnthalpy - $colder->specificEnthalpy) / 0.02);
            $this->assertRatio($state->isobaricHeatCapacity, $temperature * ($warmer->specificEntropy - $colder->specificEntropy) / 0.02);
            $this->assertRatio($state->isobaricExpansivity, ($warmer->specificVolume - $colder->specificVolume) / 0.02 * $state->density);
            $this->assertRatio($state->isothermalCompressibility, ($higher->density - $lower->density) / (0.0002 * $pressure) / $state->density);
            $this->assertRatio(
                $state->speedOfSound ** 2,
                1e6 * $state->isobaricHeatCapacity / ($state->isochoricHeatCapacity * $state->density * $state->isothermalCompressibility),
            );
        }
    }

    /**
     * Above the boiling point, air holds any amount of water, up to pure vapor.
     */
    public function test_above_the_boiling_point(): void
    {
        $this->assertThrows(OutOfRangeException::class, fn () => HumidAir::saturated(self::ATMOSPHERE, 400.0));
        $this->assertThrows(OutOfRangeException::class, fn () => HumidAir::fromRelativeHumidity(self::ATMOSPHERE, 400.0, 0.9));

        $vaporPressure = Water::saturationPressure(400.0);
        $state = HumidAir::fromRelativeHumidity(self::ATMOSPHERE, 400.0, 0.2);
        $this->assertEqualsWithDelta(0.2 * $vaporPressure, $state->waterPartialPressure, 1e-12);
        $this->assertLessThan(Water::saturationTemperature(self::ATMOSPHERE), $state->wetBulbTemperature());

        $wet = HumidAir::fromHumidityRatio(self::ATMOSPHERE, 400.0, 1e6);
        $this->assertEqualsWithDelta(Water::saturationTemperature(self::ATMOSPHERE), $wet->dewPointTemperature(), 1e-3);
    }

    /** Pure vapor has the properties of steam and is at its dew point and wet bulb when it boils. */
    public function test_pure_water_vapor(): void
    {
        $boiling = Water::saturationTemperature(self::ATMOSPHERE);
        $state = HumidAir::fromRelativeHumidity(self::ATMOSPHERE, 400.0, self::ATMOSPHERE / Water::saturationPressure(400.0));

        $this->assertEqualsWithDelta(1.0, $state->waterMassFraction, 1e-12);
        $this->assertEqualsWithDelta(Water::fromPressureAndTemperature(self::ATMOSPHERE, 400.0)->specificEnthalpy, $state->specificEnthalpy, 1e-2);
        $this->assertEqualsWithDelta($boiling, $state->dewPointTemperature(), 1e-6);
        $this->assertEqualsWithDelta($boiling, $state->wetBulbTemperature(), 1e-6);

        $pure = EquationOfState::state(self::ATMOSPHERE, 400.0, 1.0);
        $this->assertSame(INF, $pure->humidityRatio);
        $this->assertSame(INF, $pure->enthalpyPerDryAir());
        $this->assertSame(INF, $pure->entropyPerDryAir());
        $this->assertSame(INF, $pure->volumePerDryAir());
        $this->assertEqualsWithDelta($boiling, $pure->wetBulbTemperature(), 1e-6);
    }

    /** Where saturated air becomes pure vapor, the composition has no step, over ice either. */
    public function test_saturation_is_continuous_up_to_boiling(): void
    {
        foreach ([0.0004, self::ATMOSPHERE] as $pressure) {
            $boiling = Saturation::boilingTemperature($pressure, 473.0);

            $this->assertEqualsWithDelta(1.0, Saturation::waterMoleFraction($pressure, $boiling - 1e-7), 1e-7);
            $this->assertEqualsWithDelta(1.0, Saturation::referenceMoleFraction($pressure, $boiling + 1e-7), 1e-7);
        }
    }

    public function test_range_limits(): void
    {
        foreach ([[5.0, 193.0], [5.0, 473.0], [1e-9, 473.0], [1e-9, 193.0]] as [$pressure, $temperature]) {
            $this->assertGreaterThan(0.0, HumidAir::dry($pressure, $temperature)->density);
        }

        $this->assertThrows(OutOfRangeException::class, fn () => HumidAir::dry(self::ATMOSPHERE, 193.0)->wetBulbTemperature());
    }

    /**
     * @param  class-string<ExceptionInterface>  $exception
     * @param  Closure(): State  $call
     */
    #[DataProvider('invalidInputs')]
    public function test_invalid_inputs(string $exception, Closure $call): void
    {
        $this->assertThrows($exception, $call);
    }

    /**
     * @return iterable<string, array{class-string<ExceptionInterface>, Closure(): State}>
     */
    public static function invalidInputs(): iterable
    {
        $p = self::ATMOSPHERE;

        yield 'cold' => [OutOfRangeException::class, fn () => HumidAir::dry($p, 192.9)];
        yield 'hot' => [OutOfRangeException::class, fn () => HumidAir::dry($p, 473.1)];
        yield 'NaN temperature' => [OutOfRangeException::class, fn () => HumidAir::dry($p, NAN)];
        yield 'high pressure' => [OutOfRangeException::class, fn () => HumidAir::dry(5.1, 300.0)];
        yield 'zero pressure' => [OutOfRangeException::class, fn () => HumidAir::dry(0.0, 300.0)];
        yield 'NaN pressure' => [OutOfRangeException::class, fn () => HumidAir::dry(NAN, 300.0)];
        yield 'negative humidity ratio' => [InvalidArgumentException::class, fn () => HumidAir::fromHumidityRatio($p, 300.0, -0.001)];
        yield 'infinite humidity ratio' => [InvalidArgumentException::class, fn () => HumidAir::fromHumidityRatio($p, 300.0, INF)];
        yield 'NaN humidity ratio' => [InvalidArgumentException::class, fn () => HumidAir::fromHumidityRatio($p, 300.0, NAN)];
        yield 'fog' => [OutOfRangeException::class, fn () => HumidAir::fromHumidityRatio($p, 300.0, 0.03)];
        yield 'percent' => [InvalidArgumentException::class, fn () => HumidAir::fromRelativeHumidity($p, 300.0, 50.0)];
        yield 'negative relative humidity' => [InvalidArgumentException::class, fn () => HumidAir::fromRelativeHumidity($p, 300.0, -0.1)];
        yield 'NaN relative humidity' => [InvalidArgumentException::class, fn () => HumidAir::fromRelativeHumidity($p, 300.0, NAN)];
        yield 'dew point above the temperature' => [OutOfRangeException::class, fn () => HumidAir::fromDewPoint($p, 300.0, 301.0)];
        yield 'dew point above boiling' => [OutOfRangeException::class, fn () => HumidAir::fromDewPoint($p, 400.0, 380.0)];
        yield 'dew point too low' => [OutOfRangeException::class, fn () => HumidAir::fromDewPoint($p, 300.0, 190.0)];
        yield 'wet bulb above the temperature' => [OutOfRangeException::class, fn () => HumidAir::fromWetBulb($p, 300.0, 301.0)];
        yield 'wet bulb above boiling' => [OutOfRangeException::class, fn () => HumidAir::fromWetBulb($p, 400.0, 380.0)];
        yield 'wet bulb below that of dry air' => [OutOfRangeException::class, fn () => HumidAir::fromWetBulb($p, 300.0, 275.0)];
    }

    private function assertRatio(float $expected, float $actual): void
    {
        $this->assertEqualsWithDelta(1.0, $actual / $expected, 1e-6);
    }

    /**
     * @param  class-string<ExceptionInterface>  $exception
     */
    private function assertThrows(string $exception, Closure $call): void
    {
        try {
            $call();
        } catch (ExceptionInterface $thrown) {
            $this->assertInstanceOf($exception, $thrown);

            return;
        }

        $this->fail("{$exception} was not thrown.");
    }
}
