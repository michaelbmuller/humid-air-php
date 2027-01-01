<?php

namespace HumidAir\Exceptions;

/**
 * Thrown when a state lies outside the range of validity of IAPWS G8-10.
 */
class OutOfRangeException extends \OutOfRangeException implements ExceptionInterface {}
