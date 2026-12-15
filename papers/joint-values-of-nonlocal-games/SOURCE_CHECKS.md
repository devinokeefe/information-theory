# Checking the Lean sources

The checks use [MIPRE-formalization at commit `5926bdff5db621f44682a101007ef2fe3ae8d970`](https://github.com/vidick/MIPRE-formalization/tree/5926bdff5db621f44682a101007ef2fe3ae8d970), Lean `v4.35.0-rc3`, and the dependency revisions in that checkout’s `lake-manifest.json`.

## Reproduce from source

Start in the directory containing this file, in a POSIX shell with Git and Elan installed. The commands create a separate checkout, use the Mathlib cache, and build MIPRE.

```sh
checks="$(pwd)/checks"
project="$(mktemp -d)"
git -C "$project" init -q
git -C "$project" fetch --depth=1 https://github.com/vidick/MIPRE-formalization.git 5926bdff5db621f44682a101007ef2fe3ae8d970
git -C "$project" checkout --detach FETCH_HEAD
cd "$project"
lake exe cache get
lake build MIPRE
lake env lean "$checks/CheckSource.lean"
lake env lean "$checks/Extra.lean"
```

## Expected results

Both files should exit successfully. The `#check` commands print the types of the referenced declarations.

| File | `#print axioms` | `#check` |
| --- | ---: | ---: |
| [CheckSource.lean](checks/CheckSource.lean) | 20 | 6 |
| [Extra.lean](checks/Extra.lean) | 17 | 15 |

All axiom reports list exactly `propext`, `Classical.choice` and `Quot.sound` except for `MIPRE.Cost.toData_hardcode`, which uses no axioms. Lean also checks the proof of `InputProjection.recoverTag`, which recovers the encoded argument from the decider description.

## Scope of the local run

We ran both files using the project’s [prebuilt modules](https://github.com/vidick/MIPRE-formalization/releases/tag/prebuilt-main) and the pinned Mathlib cache. We checked the release digest and confirmed the commit, toolchain and Mathlib revision recorded in the bundle. The release tag moves, so the commands above use the fixed source revision.

The local run imported the compiled modules and elaborated the two files. It did not rebuild the imported libraries or independently replay their proofs. The language reductions and game classifications remain informal mathematical arguments.
