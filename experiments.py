from sudan import sudan
from encoder import encode, hamming

q = 11
k = 2
t = 3
points = list(range(7))

# Original message f(x) = 0
message = [0, 0]
word = encode(message, points, q)


def experiment(received):

    result = sudan(received, points, k, q, t)

    print("Original word:", word)
    print("Received word:", received)
    print("Actual errors:", hamming(word, received))
    print("Decoding radius:", t)
    print("Candidates:", result)
    print("List size:", len(result))

    print("------------------------")

from itertools import combinations

size_1 = 0
size_2 = 0

for positions in combinations(range(7), 3):
    received = [0] * 7

    for i, value in zip(positions, [1, 2, 3]):
        received[i] = value

    result = sudan(received, points, k, q, t)

    print(positions, received, "List size:", len(result))

    if len(result) == 1:
        size_1 += 1
    elif len(result) == 2:
        size_2 += 1

print("List size 1:", size_1)
print("List size 2:", size_2)