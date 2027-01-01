<?php

namespace HumidAir\Exceptions;

/**
 * Thrown when an iterative solver does not converge.
 */
class ConvergenceException extends \RuntimeException implements ExceptionInterface {}
