<?php

namespace HumidAir\Exceptions;

/**
 * Thrown when an argument is invalid regardless of the range of IAPWS G8-10, such as a
 * relative humidity outside 0 to 1.
 */
class InvalidArgumentException extends \InvalidArgumentException implements ExceptionInterface {}
