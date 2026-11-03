# testCases/

<!-- documentation-boundary-v1 -->

Software-contract tests use an already provisioned Python 3.13. From the
repository root, keep native BVP tests disabled:

```sh
env -u SJS_NATIVE_TESTS python3.13 -B -m unittest discover -s testCases -t .
```

`testCases/__init__.py` puts `src/` on the import path. Some provenance checks
require the Git command-line tool; checks requiring unavailable dependencies
or study scripts skip. These tests do not prove that the native initial-flow
path works.

The native BVP tests require both an installed pyoomph and
`SJS_NATIVE_TESTS=1`. Enable them only within a separately admitted
shared-compute reservation; they are not part of an ordinary test invocation.
Native verification and its resource admission remain pending.
