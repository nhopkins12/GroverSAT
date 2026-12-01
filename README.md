# GroverSAT

A Qiskit implementation of Grover's algorithm for Boolean satisfiability (SAT) problems. The oracle is constructed from a Boolean formula in conjunctive normal form (CNF) using reversible quantum gates.

BBHT search is used to find satisfying assignments when the number of solutions is unknown. Blocking clauses are used to search for additional solutions.

## Defining a SAT Problem

`n` is the number of Boolean variables and `clauses` contains the clauses of the formula.

- Positive integers represent variables and negative integers represent their negations.
- Literals within a clause are joined by OR (∨).
- Clauses are joined by AND (∧).
- Variable indices range from 1 to `n` and must not repeat within a clause.

For example, the Boolean formula **x₁ ∧ (¬x₂ ∨ x₃)** is represented as:

```python
n = 3

clauses = [
    [1],
    [-2, 3]
]
```

The satisfying assignments are `001`, `101` and `111`, displayed in Qiskit's bit order (x₃x₂x₁), with the first variable represented by the rightmost bit.