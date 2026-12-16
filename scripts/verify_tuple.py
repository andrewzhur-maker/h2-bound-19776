"""Independent check of the tuple (pure Python, no project code).
Usage:  python verify_tuple.py TUPLE.txt K D B
Checks: K distinct sorted integers; for every prime p <= K some residue class mod p is missed (admissibility; primes > K
are automatic); the number of pairs with h_j - h_i > D equals B (two independent counts).
"""
import sys
path, K, D, B = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
h = [int(x) for x in open(path).read().split()]
assert len(h) == K and len(set(h)) == K and h == sorted(h), 'not K distinct sorted integers'
sieve = bytearray([1])*(K+1); sieve[0:2] = b'\0\0'
for i in range(2, int(K**0.5)+1):
    if sieve[i]: sieve[i*i::i] = bytearray(len(sieve[i*i::i]))
primes = [p for p in range(2, K+1) if sieve[p]]
for p in primes:
    assert len({x % p for x in h}) < p, f'covers all classes mod {p}'
# long pairs: two-pointer count and brute count
cnt, j = 0, 0
for i in range(K):
    while j < K and h[j]-h[i] <= D: j += 1
    cnt += K-j
brute = sum(1 for i in range(K) for jj in range(i+1, K) if h[jj]-h[i] > D)
assert cnt == brute == B, (cnt, brute, B)
print(dict(k=K, diameter=h[-1]-h[0], D=D, long_pairs=cnt, primes_checked=len(primes), admissible=True))
