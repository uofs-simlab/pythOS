from src import fsrk, utils
from sympy import *


config = {
    "stage_parts": [1, 2, 1, 2],                            # Which part is evaluated for each stage (f1 or f2)
    "lower_order_c": [1, 1],                                # c for the lower order method
    "lower_order_A1": [                                     # A1 for the lower order method
        [1, 0],
        [1, 0]
    ],
    "lower_order_A2": [                                     # A2 for the lower order method
        [0, 0],
        [0, 1]
    ],
    "lower_order_b1": [1, 0],                               # b1 for the lower order method
    "lower_order_b2": [0, 1],                               # b2 for the lower order method
    "order": 2,                                             # Order of the result higher order method
    "stage_order": 1,                                       # Order of stages in the result higher order method
    "stage_rows": {(1, 1): None, (1, 2): [2, 4]},           # Which rows the stage order conditions apply to. Keyed as (q, part) where q is the stage order of the condition. None means all rows.
    "free": ["a_33", "a_43", "a_44", "b_3", "b_4"],         # Parameters that should remain free after solving order + stage order conditions
    "l_stable": True,                                       # Should we try to obtain nearly L-stable behaviour?
    "fixed_unknowns": {},                                   # Used to fix specific unknowns to specific values
    "error_weights": [2, 2, 2, 2, 1, 1, 1, 1, 4, 4, 1, 1, 4, 4], # How much each error condition is weighted when measuring the method's error
    "bounds": {"b_3": (0.05, 10.0)},                        # Allowed range for remaining unknowns in the final search
    "max_denom": 20,                                        # The final search gives decimals, and each one will be rounded to the nearest fraction with a max denominator of max_denom
}


# The tableau we expect to get. Taken directly from the Portero paper.
# This is not used at all in calculations, it is only used to compare at the very end.
expected_tableau = fsrk.AdaptiveFSRKTableau(
    c=Matrix([1, 1, 4/9, 1/3]),
    A1=Matrix([
        [1, 0, 0, 0],
        [1, 0, 0, 0],
        [-343/180, 0, 47/20, 0],
        [-1592/300, 0, 564/100, 0]
    ]),
    A2=Matrix([
        [0, 0, 0, 0],
        [0, 1, 0, 0],
        [0, 5/9, 0, 0],
        [0, -121/60, 0, 47/20]
    ]),
    baux1=Matrix([1, 0, 0, 0]),
    baux2=Matrix([0, 1, 0, 0]),
    b1=Matrix([1/10, 0, 9/10, 0]),
    b2=Matrix([0, 1/4, 0, 3/4])
)


# Start with the 2-part fractional implicit Euler scheme
tableau = fsrk.AdaptiveFSRKTableau(
    c=Matrix([1, 1, Symbol('c_3', real=True), Symbol('c_4', real=True)]),
    A1=Matrix([
        [1, 0, 0, 0],
        [1, 0, 0, 0],
        [Symbol('a_31', real=True), 0, Symbol('a_33', real=True), 0],
        [Symbol('a_41', real=True), 0, Symbol('a_43', real=True), 0]
    ]),
    A2=Matrix([
        [0, 0, 0, 0],
        [0, 1, 0, 0],
        [0, Symbol('a_32', real=True), 0, 0],
        [0, Symbol('a_42', real=True), 0, Symbol('a_44', real=True)]
    ]),
    baux1=Matrix([1, 0, 0, 0]),
    baux2=Matrix([0, 1, 0, 0]),
    b1=Matrix([Symbol('b_1', real=True), 0, Symbol('b_3', real=True), 0]),
    b2=Matrix([0, Symbol('b_2', real=True), 0, Symbol('b_4', real=True)])
)

ORDER = 2
FREE_PARAMS = ["a_33", "a_43", "a_44", "b_3", "b_4"]

# Get order conditions from RootedTrees.jl
order_conditions = tableau.get_all_order_conds(ORDER)
utils.print_equations(order_conditions, "Order conditions found by RootedTrees.jl:")

# Impose stage order conditions
stage_order_conditions = tableau.get_stage_order_conds(ORDER - 1, {(1, 1): None, (1, 2): [2, 4]})
utils.print_equations(stage_order_conditions, "Stage order conditions:")

equations = order_conditions + stage_order_conditions

# Get all symbols in all conditions
unknowns = set()
for eq in equations:
    unknowns.update(eq.free_symbols)

# Ensure that needed parameters are free
for name in FREE_PARAMS:
    unknowns.discard(Symbol(name, real=True))
# Get unknowns as list
unknowns = sorted(unknowns, key=str)
print(f"There are {len(unknowns)} unknowns and {len(equations)} equations.")
print(unknowns)

# Solve for the unknowns
solutions = solve(equations, unknowns, dict=True)
print(f"solve() returned {len(solutions)} solutions:")
for sol in solutions:
    print(sol)
if len(solutions) != 1:
    raise ValueError("Got multiple valid solutions!")
tableau.subs(solutions[0])

# Set all diagonal symbolic entries for A1 & A2 to be equal
a = Symbol('a', real=True)
fsrk.equalize_diagonals(tableau, [1, 2, 1, 2], a)

fsrk.solve_l_stability(tableau)

# Get which free parameters remain
params = fsrk.get_free_symbols(tableau)
print(f"Free parameters left: {params}")

error_coeff = fsrk.get_leading_error_coefficient(tableau, ORDER, [2, 2, 2, 2, 1, 1, 1, 1, 4, 4, 1, 1, 4, 4])
error_coeff = simplify(error_coeff)
print(f"Coefficient of leading term of local error: {error_coeff}")

max_abs_R = fsrk.make_max_abs_R(tableau, params)

starts = []
for v in (0.5, 1.0, 2.5):
    starts.append([v] * len(params))

bounds = []
for p in params:
    if str(p) == "b_3":
        bounds.append((0.05, 10.0))
    else:
        bounds.append((None, None))

best = fsrk.minimize_error(error_coeff, params, max_abs_R, starts, bounds)
if best is None:
    raise ValueError("No point found in given bounds")

values = {}
snapped = []
for i in range(len(params)):
    values[params[i]] = Rational(float(best.x[i])).limit_denominator(20)
    snapped.append(float(values[params[i]]))
    print(f"{params[i]} = {best.x[i]:.6f} -> {values[params[i]]}")

print(f"max |R| on the grid at the snapped values: {max_abs_R(snapped):.8f} (must be <= 1)")
tableau.subs(values)

print("")
print("EXPECTED TABLEAU:")
expected_tableau.display()
print("")
print("CALCULATED TABLEAU:")
tableau.display()
print("")
print("DIFFERENCE (Positive number -> calculated was higher than expected, negative value -> calculated was lower than expected):")
difference_tableau = tableau.difference(expected_tableau)
difference_tableau.display()