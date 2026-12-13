"""Reed–Solomon over a prime field. [a, b, c] means a + b*x + c*x**2."""

import random
from math import isqrt


def evaluate(coefficients, x, q):
    """Evaluate one polynomial at one point, modulo q."""
    # value = f(x)
    value = 0
    #enumerate = power is the index, coefficient is the value we need to multiply in
    # ** in python is power
    for power, coefficient in enumerate(coefficients):
        value += coefficient * (x ** power)
    return value % q


def encode(message, points, q):
    """Encode all points (evaluate accroding to the polynomial that we built from the message) ."""
    #check that params fits to 2 ≤ k < n ≤ q, q is prime, distinct points.
    check_code(points, len(message), q)
    #check that coefficients are in the fiels
    check_symbols(message, q)
    word = []
    for x in points:
        word.append(evaluate(message, x, q))
    return word


def hamming(u, v):
    """Number of indices that differ in 2 words u&v."""
    if len(u) != len(v):
        raise ValueError("Words must have the same length")
    distance = 0
    for i in range(len(u)):
        if u[i] != v[i]:
            distance += 1
    return distance

# Randomly select distinct positions and add a nonzero
# random value modulo q to each selected symbol.
# errors = hamming(word, received)
def corrupt(word, errors, q, seed):
    """Change exactly 'errors' distinct positions, leaving word intact."""
    check_symbols(word, q)
    if not isinstance(errors, int) or not 0 <= errors <= len(word):
        raise ValueError("Invalid number of errors")
    rng = random.Random(seed)
    #create copy of word:
    received = list(word)
    #range(len(word)) represents inidces 0,1,..,len-1
    #sample randomly choose errors amount of different indices
    positions = rng.sample(range(len(word)), errors)
    for i in positions:
        #randrange randomly choose integer from the range 1,..q-1
        #The mathematical reason why this works is that if we add a number between 1 and q-1 
        # and calculate modq, we will never obtain the original value.
        change = rng.randrange(1, q)  # Nonzero, so the symbol must change.
        received[i] = (received[i] + change) % q
    return received

#check all the values are in modq field
def check_symbols(values, q):
    for value in values:
        if not isinstance(value, int) or not 0 <= value < q:
            raise ValueError("Use integers from 0 through q-1")

#check math requiremnts for params n,k,q etc.. 
def check_code(points, k, q):
    #check q is prime:
    if not isinstance(q, int) or q < 2:
        raise ValueError("q must be prime")
    for divisor in range(2, isqrt(q) + 1):
        if q % divisor == 0:
            raise ValueError("q must be prime")
    #check 2 ≤ k < n ≤ q:
    if not isinstance(k, int) or not 2 <= k < len(points) <= q:
        raise ValueError("Require 2 <= k < n <= q")
    #check the points are in the field
    check_symbols(points, q)
    #Use distinct evaluation points
    if len(set(points)) != len(points):
        raise ValueError("Use distinct evaluation points")

#for decoders use
#received is the word the accepting side accepted
#t is decoding radius:The maximum number of errors we are willing to accept in the decoder(max dhamming)
def check_input(received, points, k, q, t):
    check_code(points, k, q)
    check_symbols(received, q)
    #both lists represents y, x coordinates of the same points accordingly
    if len(received) != len(points):
        raise ValueError("Each point needs one received symbol")
    #by definition
    if not isinstance(t, int) or t < 0:
        raise ValueError("The radius must be a nonnegative integer")
