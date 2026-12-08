# T3D-lyh source snapshot

The [public source directory](https://github.com/Yihui-L/T3D-websites/tree/main/Source-Code/T3D-lyh) contains a complete copy of the maintained version in `Yihui-L/T3D-docs/T3D-lyh/`, including its tests, input fixtures, package metadata and license. The manual and both ReLU cases describe this revision.

| Record | Identifier |
| --- | --- |
| Upstream release | [gyrokinetics/t3d](https://bitbucket.org/gyrokinetics/t3d), v0.1.0, source commit `74a06dfdf8e005e6bc72ef79859413ba69abd626` |
| Maintained source revision | `d5ac1fe128b7ab0c841b213890e7e9d8b56920f3` |
| Source archive used for verification | Private repository `Yihui-L/T3D-docs`, commit `187f015bdb2610baf749bd8889ac3fba8fbebd04`, directory `T3D-lyh/` |
| Public copy | `Yihui-L/T3D-websites`, branch `main`, directory `Source-Code/T3D-lyh/` |
| Shared Git tree | `4f482a9d83a76a437572a04a5ace940328ad2b69` (164 tracked files) |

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

The [change record](https://yihui-l.github.io/T3D-websites/Source-Code/changes.html) traces transport history, geometry and discrete power balance (`fc4a678`), residuals, sources and backend job isolation (`0598b7e`), solver controls, diagnostics and external closures (`b8197ee`), face constraints, source consistency and geometry diagnostics (`6ecc1c6`), and prescribed radial flux input (`d5ac1fe`).

The source retains its [GPL-3.0-or-later notice](https://github.com/Yihui-L/T3D-websites/blob/main/Source-Code/T3D-lyh/LICENSE). The [full GPLv3 text](GPL-3.0.txt) accompanies the snapshot.
