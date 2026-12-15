# Reproducing the finite checks

Run these commands from the directory containing this file, using Python 3.10 or later with assertions enabled. Each script uses only the standard library. The expected output follows its command. The examples are deterministic and use integer, rational and finite-field arithmetic.

These checks cover specific finite identities and failure cases. They do not implement the verifier or the full entropy construction, certify uniform estimates, compute regularized rates, or establish any of the range theorems.

## Addresses, rewards and calibration

The test compares all distinct ordered pairs of nonempty one-coordinate addresses of lengths up to six. It computes the payments by halving the count at each layer of a binary amount. For suffixes through depth four it checks the exact base-four payment and the largest admitted value at that depth. The normalizer 19 is illustrative and has no role in estimating the size of a witness.

The second part reads literal $64j$-bit prefixes, including their padding, and preserves leading zeros in the suffix. Illustrative program identifiers and rational parameters depending on all 64 address coordinates exercise both signs of the calibration formula. The negative controls round a grid point in the wrong direction and omit the digit offset from the address.

```sh
python -B -W error checks/calibration.py
```

```text
15750 ordered address pairs and 1944 admitted suffix paths
30 calibrated prefixes including 18 exact grid points
Negative controls detected a reversed grid direction and a zero-extension collision
PASS (integer and rational arithmetic)
```

## Row sampling and split labels

Enumerating the planes in $\mathbb F_7^4$ gives the probability of containing one fixed line. Among planes disjoint from a specified coordinate plane, the script counts how often each eligible line occurs.

A separate two-position example uses three arms with row dimension one and column planes in four dimensions. The script computes the intersection dimension by elimination over $\mathbb F_7$ for each subset of active positions. It compares this with the sum of the predicted contributions, varying retention, latent membership, enlargement and the nonzero scaling of matched edges. A bridge belongs to the permanent space even when its destination is inactive. Removing it changes the answer. The example tests the linear algebra at small dimensions only.

```sh
python -B -W error checks/retention.py
```

```text
2850 planes, 57 containing a fixed direction, 392 equally weighted lines
3456 active-subset nullities and 864 affine rank averages checked
Dropping the permanent bridge at an inactive destination fails in 54 selected cases
PASS (finite-field, integer and rational arithmetic)
```

## Weyl shifts and rational change of basis

The script splits flag probabilities over shifts, including laws with a zero mass, and checks the endpoint entropy bounds by exponentiating integer multiples of the entropies. For each orbit length $2,3,6$, it works with four orbits. It checks the squared lengths from Gram–Schmidt, the four-square normalization and the rational orthogonal matrix obtained by conjugating a diagonal Weyl phase. Reversing the phase rotation can leave a nonrational entry. The script also checks orbit counts at alphabet size 49 and shows why the same grouping into fours fails at size seven.

```sh
python -B -W error checks/weyl.py
```

```text
36 flag splittings with exact endpoint entropy bounds
784 rational entries in three orthogonal descent matrices
Negative controls detected a reversed phase rotation and incomplete orbit groups
PASS (integer and rational arithmetic)
```

## Equal classical and private capacities

The local calculation uses three controls and four-level swaps. It traces the environment on matrix units and checks the diagonal characters in all six nonzero modes. At two sites the input has correlated control amplitudes, fixed pure auxiliary inputs and trivial data. The script sums amplitudes in each output matrix entry and character before squaring. It checks the purity bound at $\theta=1/2,1$ for nine pairs of output maps. Ignoring collisions gives too small a bound when both maps are constant.

For $m=r=1$ the script enumerates all nonzero images of a difference under the invertible linear maps. It also checks the output support on both branches. On failure the zero mode and every other mode must use the same singleton alphabet.

The last line before PASS describes a deliberate error. Take a flagged data channel that transmits its seven-level input with probability $\alpha=1/49$ and replaces it by the tracial state otherwise. The charge bound holds with $h=(1-\alpha)\log 7$ by the entropy chain rule on the retained subset, with equality on pure product inputs. Put $p=1/49$, $\theta=1/98$ and $b=98^{98}$. The prescribed rate is $2\log(7)/49$. If only the zero mode fills seven labels uniformly on failure, an equiprobable choice of modes zero and one gives a failure-branch output law $(8,1,1,1,1,1,1)/14$. Its mutual information $I$ satisfies $14I=14\log 14-8\log 8-7\log 7$. The script verifies $48I>2\log 7$ exactly. The failure branch alone would therefore exceed the rate.

```sh
python -B -W error checks/controls.py
```

```text
144 swap matrix units and 294 character inner products
18 two-site purity bounds including merged and injective outputs
Success collision probability 8/57, with a singleton failure alphabet
A padded zero mode on failure exceeds the claimed rate in the test channel
PASS (finite-field, integer and rational arithmetic)
```

## Quantum branches and the formation state

With a seven-level data system the permanent shift precedes the controlled phase. The script checks the coherent shift register on every data matrix unit at fixed control, including both copy choices. Reversing the order can change that register. Three classical examples test the active-subset entropy comparison with equality and strict inequality. A four-flag law checks the probability used to simulate nonzero flags from intact slots.

The formation example uses flag weights $(5,8,0)/13$, seven shifts per flag and four rational amplitudes per shift. It checks the first marginal on every matrix unit, and detects a change in purity if the square index is copied to both sides. With Fourier mode labels on both sides it evaluates the Gram matrix of 42 vectors and all seven possible phase sums for the normalized projector. A fixed computational mode label can leave a nonrational entry.

```sh
python -B -W error checks/dilation.py
```

```text
686 coherent branch matrices, with a reversed-order failure
9 conditional entropy comparisons and a four-flag simulation
294 reduced matrix units and a rank-42 rational projector with Fourier tags
PASS (finite-field, integer and rational arithmetic)
```
