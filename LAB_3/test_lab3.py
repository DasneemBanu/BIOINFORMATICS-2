
import sys
from pathlib import Path

# Allow Python to find the Lab 3 module
sys.path.insert(
    0,
    str(Path(__file__).resolve().parent)
)

from lab3_sequence_matching import (
    revcomp,
    naive,
    boyer_moore
)

print("\n========== LAB 3 FUNCTION TESTS ==========\n")

# TEST 1: Reverse Complement
print("TEST 1: Reverse Complement")

result = revcomp("CTGTCGA")

print("Input:    CTGTCGA")
print("Expected: TCGACAG")
print("Actual:  ", result)

assert result == "TCGACAG"

print("PASS!\n")


# TEST 2: Naive Matching
print("TEST 2: Naive Matching")

result = naive(
    "GCGTA",
    "GTCTAAGCTAGGCGTA"
)

print("Expected: [11]")
print("Actual:  ", result)

assert result == [11]

print("PASS!\n")


# TEST 3: Boyer-Moore Matching
print("TEST 3: Boyer-Moore Matching")

result = boyer_moore(
    "GCGTA",
    "GTCTAAGCTAGGCGTA"
)

print("Expected: [11]")
print("Actual:  ", result)

assert result == [11]

print("PASS!\n")


# TEST 4: Compare Both Algorithms
print("TEST 4: Algorithm Agreement")

pattern = "GAATTC"
text = "AAGAATTCTTGAATTC"

naive_result = naive(pattern, text)
bm_result = boyer_moore(pattern, text)

print("Naive:      ", naive_result)
print("Boyer-Moore:", bm_result)

assert naive_result == bm_result

print("PASS!\n")


print("========== ALL TESTS PASSED ==========")
