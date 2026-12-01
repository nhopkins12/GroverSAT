import math
import random
import matplotlib.pyplot as plt
from qiskit import QuantumCircuit, transpile
from qiskit.quantum_info import Statevector
from qiskit.visualization import plot_histogram
from qiskit_aer import AerSimulator

#Problem Statement:
#Constructing a Generalised SAT Oracle from a CNF Formula
#Using a Grover Diffuser and BBHT Search to Find Satisfying Assignments
#Sequential Control Reduction using Toffoli Gates
def reduce_controls(circuit: QuantumCircuit, controls: list[int], workspace: list[int] ) -> tuple[list[int], list[tuple[int, int, int]]]:
    
    controls_copy = controls.copy()
    operations = list()

    #Reducing the Controls to Two Qubits, Recording Each Intermediate AND
    while len(controls_copy) > 2:
        control_a = controls_copy[0]
        control_b = controls_copy[1]
        target = workspace[len(operations)]
        operations.append((control_a, control_b, target))
        controls_copy = [target] + controls_copy[2:]

        circuit.ccx(control_a, control_b, target)

    return controls_copy, operations


#Reversing Toffoli Operations to Restore Workspace Qubits
def uncompute( circuit: QuantumCircuit, operations: list[tuple[int, int, int]]):

    for operation in reversed(operations):
        circuit.ccx(operation[0], operation[1], operation[2])

#Defining Reversible AND Operation for any Number of Controls
def compute_and(circuit: QuantumCircuit, controls: list[int], workspace: list[int], target: int):
    controls_length = len(controls)

    #An Empty Conjunction is True, a Single Control Requires only CX
    if controls_length == 0:
        circuit.x(target)
    elif controls_length == 1:
        circuit.cx(controls[0], target)
    else:
        #Computing the AND into the Target and Uncomputing the Workspace
        remaining, operations = reduce_controls(circuit, controls, workspace)
        circuit.ccx(remaining[0], remaining[1], target)
        uncompute(circuit, operations)


#Defining Reversible Clause Evaluation using De Morgan's Law
def compute_clause(circuit: QuantumCircuit, clause: list[int], workspace: list[int], target: int):

    controls = list()

    #Converting Signed Literals to Qubit Indices and Negating Positive Literals
    for i in clause:
        control = abs(i)-1
        controls.append(control)
        if i > 0:
            circuit.x(control)

    #Computing the Unsatisfied Clause Condition and Inverting the Target
    compute_and(circuit, controls, workspace, target)

    circuit.x(target)

    #Restoring the Original Computational Qubits
    for i in range(len(controls)):
        if clause[i] > 0:
            circuit.x(controls[i])


#Conditional Phase Inversion for an Arbitrary Number of Controls
def mark_phase(circuit: QuantumCircuit, controls: list[int], workspace: list[int]):
    controls_length = len(controls)

    #Applying the Phase Inversion when All Controls are One
    if controls_length == 0:
        circuit.global_phase += math.pi
    elif controls_length == 1:
        circuit.z(controls[0])
    else:
        remaining, operations = reduce_controls(circuit, controls, workspace)
        circuit.cz(remaining[0], remaining[1])
        uncompute(circuit, operations)

#SAT Oracle Construction
def create_sat_oracle(clauses: list[list[int]], n: int) -> QuantumCircuit:

    #Allocating Shared Workspace for Clause Evaluation and Phase Inversion
    W = (max(0, len(clauses)-2, max([len(sublist) for sublist in clauses])-2))
    
    total_qubits = n + len(clauses) + W

    targets = list(range(n, n+len(clauses)))
    workspace = list(range(n+len(clauses), n+len(clauses)+W))

    qc = QuantumCircuit(total_qubits)

    #Constructing the Circuit for Computing all Clause Outputs
    qc_clauses = QuantumCircuit(total_qubits)
    for i, clause in enumerate(clauses):
        compute_clause(qc_clauses, clause, workspace, targets[i])

    #Computing Clause Outputs, Marking Satisfying States and Uncomputing
    qc.compose(qc_clauses, inplace=True)
    mark_phase(qc, targets, workspace)
    qc.compose(qc_clauses,inplace=True)

    return qc

#Diffuser Construction - Grover, A Fast Quantum Mechanical Algorithm for Database Search (1996), arXiv:quant-ph/9605043
def create_diffuser(n: int) -> QuantumCircuit:

    #Allocating Workspace for the Phase Inversion
    W=max(0,n-2)

    controls = list(range(n))
    workspace = list(range(n, n+W))

    qc = QuantumCircuit(n+W)
    #Changing Basis, Marking the Zero State and Restoring the Basis
    qc.h(controls)
    qc.x(controls)
    mark_phase(qc, controls, workspace)
    qc.x(controls)
    qc.h(controls)

    return qc

#Calculating Grover Iterations for a Known Number of Solutions - Boyer et al., arXiv:quant-ph/9605034
def calculate_iterations(n: int, solutions: int) -> int:

    #Number of Possible Boolean Assignments
    N = 2**n

    if solutions == 0:
        return 0

    #Calculating the Iteration Count near the First Amplification Peak
    theta = math.asin(math.sqrt(solutions/N))

    iters = round((math.pi/(4*theta))-0.5)

    return iters

#Constructing Grover's Algorithm using the Oracle and Diffuser
def create_grover_circuit(oracle: QuantumCircuit, diffuser: QuantumCircuit, iterations: int, n: int) -> QuantumCircuit:

    #Reusing Ancillary Qubits between the Oracle and Diffuser
    Q = max(oracle.num_qubits, diffuser.num_qubits)

    qc = QuantumCircuit(Q)
    #Initialising only the Computational Qubits into Superposition
    qc.h(list(range(n)))

    for _ in range(iterations):
        qc.compose(oracle, qubits=list(range(oracle.num_qubits)), inplace=True)
        qc.compose(diffuser, qubits=list(range(diffuser.num_qubits)), inplace=True)

    return qc


#Classical Verification of a Measured SAT Assignment
def evaluate_sat(bitstring: str, clauses: list[list[int]]) -> bool:
    #Reversing Qiskit Bit Order to Match the Literal Indices
    q_bitstring = bitstring[::-1]

    #Checking that at Least One Literal in Every Clause is Satisfied
    for clause in clauses:
        satisfied = False
        for operation in clause:
            if (q_bitstring[abs(operation)-1] == "1") == (operation > 0):
                satisfied = True
                break
        if not satisfied:
            return False
    return True


#Defining Measurement Simulation using AerSimulator
def simulate(circuit: QuantumCircuit, n: int, shots: int = 1024) -> dict[str, int]:
    #Creating a Separate Circuit to Measure only the Computational Qubits
    measured_circuit = QuantumCircuit(circuit.num_qubits, n)
    measured_circuit.compose(circuit, inplace=True)
    measured_circuit.measure(range(n), range(n))

    simulator = AerSimulator()
    compiled_circuit = transpile(measured_circuit, simulator)
    result = simulator.run(compiled_circuit, shots=shots).result()
    return result.get_counts()


#BBHT Search - Boyer, Brassard, Hoyer and Tapp, Tight Bounds on Quantum Searching (1998), arXiv:quant-ph/9605034
#SAT Search with an Unknown Number of Solutions using BBHT
def solve_sat(clauses: list[list[int]], n: int, max_attempts: int = 100) -> str | None:

    oracle = create_sat_oracle(clauses, n)
    diffuser = create_diffuser(n)

    N = 2**n
    b = 1.0
    growth_factor = 1.2

    #Randomising Grover Iterations within a Gradually Increasing Bound
    for _ in range(max_attempts):

        iterations = random.randrange(math.ceil(b))

        qc = create_grover_circuit(
            oracle, diffuser, iterations, n
        )

        #Measuring and Verifying a Single Assignment
        counts = simulate(qc, n, shots=1)

        result = next(iter(counts))

        if evaluate_sat(result, clauses):
            return result

        #Increasing the Iteration Bound up to the Square Root of the Search Space
        b = min(b * growth_factor, math.sqrt(N))

    #Search Budget Exhausted, not a Proof of Unsatisfiability
    return None


#Finding Multiple Solutions using Blocking Clauses
def solve_all_sat(clauses: list[list[int]], n: int, max_attempts: int = 100) -> list[str]:

    #Copying the CNF to Preserve the Original Formula
    clauses_copy = clauses.copy()
    solutions = list()

    while len(solutions) < 2**n:
        solution = solve_sat(clauses_copy, n, max_attempts)

        #Stopping when the Search Budget is Exhausted, Completeness not Guaranteed
        if solution is None:
            break

        solutions.append(solution)
        #Constructing a Clause which Excludes the Discovered Assignment
        blocking_clause = list()

        for i, bit in enumerate(solution[::-1]):
            if bit == "1":
                blocking_clause.append(-(i+1))
            else:
                blocking_clause.append(i+1)

        clauses_copy.append(blocking_clause)

    return solutions


#Validating Oracle Phase Inversion and Ancilla Restoration
def validate_oracle(oracle: QuantumCircuit, clauses: list[list[int]], n: int) -> tuple[Statevector, int]:

    qc = QuantumCircuit(oracle.num_qubits)
    qc.h(list(range(n)))
    qc.compose(oracle, inplace=True)

    state = Statevector.from_instruction(qc)
    amplitude = 1/math.sqrt(2**n)
    solutions = 0

    #Classically Checking the Phase of Every Assignment in the Uniform Superposition
    for i in range(2**n):
        bitstring = format(i, f"0{n}b")

        if evaluate_sat(bitstring, clauses):
            expected = -amplitude
            solutions += 1
        else:
            expected = amplitude

        assert abs(state.data[i]-expected) < 1e-10, f"Incorrect phase for {bitstring}"

    #Checking that all Ancillary Qubits have Returned to Zero
    for i in range(2**n, len(state.data)):
        assert abs(state.data[i]) < 1e-10, "Oracle ancillas not uncomputed"

    return state, solutions


#Validating the Diffuser using Computational Basis States
def validate_diffuser(diffuser: QuantumCircuit, n: int) -> None:

    N = 2**n

    #Preparing and Testing Each Computational Basis State
    for i in range(N):
        qc = QuantumCircuit(diffuser.num_qubits)

        for j in range(n):
            if (i >> j) & 1:
                qc.x(j)

        qc.compose(diffuser, inplace=True)
        state = Statevector.from_instruction(qc)

        #Comparing with the Negative of the Conventional Grover Diffuser
        for j in range(N):
            if i == j:
                expected = 1-2/N
            else:
                expected = -2/N

            assert abs(state.data[j]-expected) < 1e-10, f"Incorrect diffuser amplitude for {i}, {j}"

        #Checking Workspace Restoration
        for j in range(N, len(state.data)):
            assert abs(state.data[j]) < 1e-10, "Diffuser workspace not uncomputed"


#Calculating the Proportion of Satisfying Measurements
def calculate_success_rate(counts: dict[str, int], clauses: list[list[int]]) -> float:

    successful = 0

    for bitstring, count in counts.items():
        if evaluate_sat(bitstring, clauses):
            successful += count

    return successful/sum(counts.values())


#Displaying Oracle Amplitudes and Grover Measurement Results
def visualise_results(oracle_state: Statevector, grover_state: Statevector, counts: dict[str, int], n: int) -> None:

    states = list()

    for i in range(2**n):
        states.append(format(i, f"0{n}b"))

    #Displaying Oracle Phase Inversion
    plt.figure()
    plt.bar(states, oracle_state.data[:2**n].real)
    plt.title("SAT Oracle Phase Inversion")
    plt.xlabel("State")
    plt.ylabel("Amplitude")
    plt.xticks(rotation=90)
    plt.tight_layout()

    #Displaying the Final Computational Probability Distribution
    probabilities = grover_state.probabilities_dict(list(range(n)))

    plt.figure()
    plt.bar(list(probabilities.keys()), list(probabilities.values()))
    plt.title("Grover Probability Distribution")
    plt.xlabel("State")
    plt.ylabel("Probability")
    plt.xticks(rotation=90)
    plt.tight_layout()

    #Displaying Simulated Measurement Counts
    plot_histogram(counts)
    plt.show()


#Defining the SAT Problem and Demonstrating the Algorithm

n = 3
shots = 1024

clauses = [
    [1],
    [2, 3]
]

#Constructing and Validating the Quantum Operators
oracle = create_sat_oracle(clauses, n)
diffuser = create_diffuser(n)

oracle_state, solutions = validate_oracle(oracle, clauses, n)
validate_diffuser(diffuser, n)

#Demonstrating Grover Search with a Known Solution Count
iterations = calculate_iterations(n, solutions)
qc = create_grover_circuit(oracle, diffuser, iterations, n)

grover_state = Statevector.from_instruction(qc)
counts = simulate(qc, n, shots)





#Displaying SAT Problem
print("SAT Problem")
print("Variables:", n)
print("Clauses:", clauses)

#Displaying Grover Search Results
print("\nGrover Search")
print("Qubits:", qc.num_qubits)
print("Iterations:", iterations)
print("Success rate:", f"{calculate_success_rate(counts, clauses):.2%}")

#Demonstrating Search without Prior Knowledge of the Solution Count
solution = solve_sat(clauses, n)

print("\nBBHT Search")
print("Solution:", solution)

#Discovering Multiple Satisfying Assignments
all_solutions = solve_all_sat(clauses, n)

print("Solutions:", sorted(all_solutions))
print("Expected number of solutions:", solutions)

#Displaying Quantum Circuit Diagrams
oracle.draw("mpl").suptitle("SAT Oracle")
diffuser.draw("mpl").suptitle("Grover Diffuser")
qc.draw("mpl").suptitle("Grover Search Circuit")

#Displaying Simulation Results
visualise_results(oracle_state, grover_state, counts, n)