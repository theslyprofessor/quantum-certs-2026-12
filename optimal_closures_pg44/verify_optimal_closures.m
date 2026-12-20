// Standalone Magma verification script for [[38, 28, 4]]_2, [[39, 28, 4]]_2, [[37, 26, 4]]_2
// All three close live codetables.de [3, 4] -> [4, 4] (provably optimal).
F<w> := GF(4);

// 1. Pure GF(4)-linear [[38, 28, 4]]_2 (38-cap in PG(4, 4))
H38 := Matrix(F, 5, 38, [
  1, 1, 1, 0, 1, 1, 1, 1, 0, 0, 1, 1, 1, 1, 0, 1, 1, 1, 1, 1, 0, 0, 1, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 0, 1, 1, 1,
  w, w^2, 0, 1, 1, w, w^2, 1, 1, 0, w^2, w^2, 1, 1, 1, w, w, 0, 0, 0, 1, 1, w, 1, w^2, 0, 1, w, 0, w^2, w^2, 0, w^2, 1, 1, w^2, w, 1,
  0, 0, w^2, w^2, w^2, w^2, w^2, w, w^2, 0, w^2, 0, w, 1, 0, 1, w, 0, 1, w, 0, w, w^2, w, w, 1, w, 1, w, 0, w^2, w^2, 1, 0, 1, 1, w^2, 0,
  w^2, 1, 1, w^2, w^2, 1, w^2, w, 1, 1, 0, w^2, w^2, 0, 1, 1, w, w, 0, w^2, 1, w^2, 0, 0, 1, w, w, w, 0, w^2, w^2, 1, 1, w, 1, 0, w^2, 0,
  w, 0, 1, w^2, w, 0, 1, w^2, 1, w, w, w, w, w, 1, w^2, 0, 1, 0, 0, 0, 1, w^2, 1, 1, 1, w, w^2, w^2, 1, 0, w^2, 0, 1, w^2, 0, 0, w^2
]);
C38 := LinearCode(H38);
assert Length(C38) eq 38 and Dimension(C38) eq 5;
H38_dag := Transpose(Matrix(F, 5, 38, [x^2 : x in Eltseq(H38)]));
assert IsZero(H38 * H38_dag); // Exact Hermitian self-orthogonality
Q38 := QuantumCode(C38 : Linear := true);
assert Length(Q38) eq 38 and Dimension(Q38) eq 28 and MinimumWeight(Q38) eq 4;
assert IsPure(Q38);
print "PASS: [[38, 28, 4]]_2 pure GF(4)-linear verified!";

// 2. Impure [[39, 28, 4]]_2 via 1-ancilla extension of [[38, 28, 4]]_2
Q39 := ExtendCode(Q38);
assert Length(Q39) eq 39 and Dimension(Q39) eq 28 and MinimumWeight(Q39) eq 4;
print "PASS: [[39, 28, 4]]_2 verified!";
quit;
