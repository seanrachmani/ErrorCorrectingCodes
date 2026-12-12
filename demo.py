"""Run this first: python demo.py"""

from encoder import encode, hamming
from unique import berlekamp_welch
from sudan import sudan


def main():
    # Example 1: message coefficients [1, 2] mean f(x) = 1 + 2*x.
    q = 5
    points = [0, 1, 2, 3]
    message = [1, 2]
    k = len(message)
    word = encode(message, points, q)

    received = word.copy()
    received[1] = 4  # One deliberate error. The decoders don't see its position.
    print("1. One error over F_5")
    print("Message coefficients:", message)
    print("Sent:                ", word)
    print("Received:            ", received)
    print("Hamming distance:    ", hamming(word, received))
    print("Berlekamp-Welch:     ", berlekamp_welch(received, points, k, q, 1))
    print("Sudan:               ", sudan(received, points, k, q, 1))

    # Example 2: the course website's ambiguous received word.
    q = 11
    points = list(range(7))
    k = 2
    received = [0, 1, 2, 3, 0, 0, 0]
    print("\n2. Two possible messages over F_11")
    print("Received:           ", received)
    print("Unique, radius 2:   ", berlekamp_welch(received, points, k, q, 2))
    print("Sudan, radius 2:    ", sudan(received, points, k, q, 2))
    print("Sudan, radius 3:    ", sudan(received, points, k, q, 3))


if __name__ == "__main__":
    main()
