# T3D-lyh source snapshot

The [public source directory](https://github.com/Yihui-L/T3D-websites/tree/main/Source-Code/T3D-lyh) contains a complete copy of the maintained version in `Yihui-L/T3D-docs/T3D-lyh/`, including its tests, input fixtures, package metadata and license. The manual describes this revision. Both ReLU cases retain their original `d5ac1fe` results and inputs. The [two-temperature case](../W7X-ReLU-TeTi/README.md) also includes opt-in scaling inputs for the current release.

| Record | Identifier |
| --- | --- |
| Upstream release | [gyrokinetics/t3d](https://bitbucket.org/gyrokinetics/t3d), v0.1.0, source commit `74a06dfdf8e005e6bc72ef79859413ba69abd626` |
| Maintained source revision | `b0aa045ae62e9dd6759b608ed8e2d8b86b88a324` |
| Source archive used for verification | Private repository `Yihui-L/T3D-docs`, commit `508e21ed893ee7c2543a5e21ef40cccf032063a6`, directory `T3D-lyh/` |
| Public copy | `Yihui-L/T3D-websites`, branch `main`, directory `Source-Code/T3D-lyh/` |
| Shared Git tree | `0e5145d605834e9bb3923cd2d173dbea0a268b48` (169 tracked files) |

## Verify the source copy

From the parent directory of the two local clones, fetch each repository’s current default branch and resolve the source directories to their Git tree IDs. Reading the private archive requires access to that repository.

```sh
git -C T3D-docs fetch origin main
git -C T3D-docs rev-parse FETCH_HEAD:T3D-lyh
git -C T3D-websites fetch origin main
git -C T3D-websites rev-parse FETCH_HEAD:Source-Code/T3D-lyh
```

Matching tree IDs verify that all tracked paths, file modes and contents match recursively. For the revisions documented above, both commands return the shared tree in the table. The source archives can have different repository commit IDs because each also tracks files outside the source directory.

## Changes and license

The [change record](https://yihui-l.github.io/T3D-websites/Source-Code/changes.html) traces transport history, geometry and discrete power balance (`fc4a678`), residuals, sources and backend job isolation (`0598b7e`), solver controls, diagnostics and external closures (`b8197ee`), face constraints, source consistency and geometry diagnostics (`6ecc1c6`), prescribed radial flux input (`d5ac1fe`), opt-in geometry scaling and SFINCS result validation (`42eed17`), and SFINCS resolution checks, transport verification and optional reuse (`b0aa045`).

The source retains its [GPL-3.0-or-later notice](https://github.com/Yihui-L/T3D-websites/blob/main/Source-Code/T3D-lyh/LICENSE). The [full GPLv3 text](GPL-3.0.txt) accompanies the snapshot.
