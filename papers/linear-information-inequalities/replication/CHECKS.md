# Replication checks for linear information inequalities and bag containment

Run the commands below in the directory containing this file. They were tested with Python 3.12.10 and use only its standard library. Keep assertions enabled. The scripts reject optimized execution. The option `-B` suppresses creation of bytecode files. No data files, network access or configuration are required.

The checks cover one explicit recognizer, its coefficient template, a small binary linear realization and finite examples of the query reduction. The interpreter is an independent implementation. Running times and expanded coefficient counts refer to this implementation, since the same number of instructions need not give the same runtime or coefficient cancellations. All checks use integer arithmetic, rational arithmetic or exact binary row reduction.

## Interpreter and cutoff

```sh
python -B interpreter.py
```

The 13 counters in order are P, C, D, N, B, W, R, O, U, V, X, Y, Z. The input occupies the first three, with the remaining ten initially zero. The recognizer checks for a tuple \((1,s,s^2)\), saves the code, then interprets the three-counter list starting at the first address. The core has 79 nonhalting states including rejection. Five checks of zero scratch counters and eight no-operations on the fetch path bring the total to 92. Timing includes these states. Halt is address 0 and the rejection loop is address 79.

An independent evaluator decodes fields with integer low-bit operations. The script compares its simulated fetch configurations against the elementary counter implementation on 101 codes from 0 to 100. It also checks 403 incorrect input tuples and 83 targeted fetch cases, including missing fields, invalid opcodes, ignored tails and programs using a second address. The 83 cases begin at the validated fetch invariant. Comparisons stop at halt, rejection, a repeated configuration or the first 25 fetches. A finite prefix comparison makes no claim about eventual nontermination.

For the halting code \(7\), encoding just \((0,0,0)\), the input is \((1,7,49)\). The script checks the multinomial recurrence on its entire finite grade box, the three readouts and the two bounds on the ratio of joint entropy to \(P_7\). It uses the exact lane counts without allocating the full carrier arrays.

Expected stdout follows.

```text
instruction counts {'D': 52, 'I': 31, 'J': 9}
t, p, q, variables, padded variables, relation arity 144 94 336 4672 6048 6050
D, E, 14E/L+16b+2 53248 19968 46802
tested invalid input tuples, full input tuples, additional fetch cases 403 101 83
code, m, T, readouts, P_k 7 57 394 [2783008800, 19481061600, 136367431200] 2783008800
exact a_7 126796441984244052143929959140372769112404227569545793761675879827281646110747250086536368510389782319201539392337241809118444729027245692264943084694954775150592/3221075
two joint-rank ratio bounds verified
```

To inspect the actual instructions, the optional command below emits the 92 lines in [program.txt](program.txt), in address order. Each line gives an address, operation, counter and destination or destinations. D decrements a positive counter and jumps to the first destination, or takes the second destination on zero. I increments and jumps. J leaves counters unchanged and jumps. The dash stands for no counter.

```sh
python -B interpreter.py --list
```

## Expanded entropy coefficients

```sh
python -B check_template.py
```

This script imports the adjacent interpreter and expands the integer coefficients of \(-P_k\). It constructs the carriers, masks, tests, shifts, edge variables, recoveries and independence terms. It checks the defect on two explicit entropy functions, a single bit shared by all variables and distinct independent bits. It also checks zero third differences in the parameter at \(k=1,2,3,4\). The output for \(k=1,7\) reports the number of nonzero coefficients after collection, the lengths of the positive and negative occurrence lists, and the number of atoms per query. The repeated lists themselves are represented by their multiplicities. Padding from 4,672 to 6,048 variables changes the query arity without adding nonzero entropy coefficients.

Expected stdout follows.

```text
variables, directed rows, edges 4672 146 336
recoveries, independences, total correlation 61840 1396 1
defect on one shared bit, on independent bits 1399 64080
k, signed support size, A, B, atoms per side 1 121613 20203143174 19756179462 399136922281983615025
k, signed support size, A, B, atoms per side 7 121617 505078579326 493904486526 249460576378288572227329
```

## Binary linear witness

```sh
python -B check_linear_witness.py
```

This direct check uses a smaller one-counter example with \(L=2\) and accepted input 1. Its active path decrements, takes a zero branch and increments. Both directions of the equality row are included. The script creates the full binary observations, tests all conditional recoveries by row-space containment, tests independence by additivity of ranks and verifies total correlation and the readout. There are four independent 441-bit carriers. This example exercises all guard types and displacements in a size that permits direct elimination.

Expected stdout follows.

```text
binary variables 260 carrier rank 441 total rank 1764
recoveries and independence excluding total correlation 804
all specified defects zero, single readout 4
checks by kind {'mask': 20, 'test': 16, 'vertical': 4, 'vertical independent': 4, 'vertical inverse': 4, 'vertical test': 16, 'V': 72, 'J': 72, 'G': 72, 'G independent': 72, 'V inverse': 72, 'edge test': 144, 'lift edge': 72, 'target': 36, 'source': 56, 'edge tuple': 72}
```

## Weighted arrays and connected queries

```sh
python -B check_queries.py
```

On two binary data coordinates the script enumerates the 80 nonzero arrays with entries in \(\{0,1,2\}\). Each of the two ordered lists independently ranges over all 13 lists of length at most two of nonempty coordinate subsets, allowing repeats and the empty list. For each pair and array it checks the quantitative lower bound on the log-ratio by exponentiating after clearing probability denominators. For the indicators that are uniform on the occupied joint and marginal supports it checks the exact ratio formula separately.

For all 338 compiled query sides it checks the atom counts, lack of repeated arguments or atoms, connectedness and the depth-two join trees. On six chosen list pairs with each of two databases it enumerates assignments directly and compares both counts to the array expressions. These examples use relation arity four, obtained by adding two columns to the two data coordinates.

Expected stdout follows.

```text
integer log-sum inequalities checked 13520
quasi-uniform indicator ratios checked 1859
join trees verified 338
direct assignment comparisons 12
one-slice zero-one violation counts 16 4
```

## Scope

The finite checks provide reproducible tests of the implementation and numerical claims. The universal entropy, computability and domain-size assertions require mathematical arguments. The examples do not decide validity for arbitrary input forms or enumerate a large domain realizing the 13-counter witness.
