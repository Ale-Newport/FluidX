# Security policy

## Supported versions

Security fixes go into the latest release and into `main`. Older releases are not patched.

## Reporting a vulnerability

Please do not open a public issue for a security problem. Report it privately through GitHub's
[private vulnerability reporting](https://github.com/Ale-Newport/FluidX/security/advisories/new) (the
"Report a vulnerability" button on the Security tab).

Include what you found, how to reproduce it (a scene, mesh or replay file that triggers it is ideal), and what an
attacker could do with it. You should get an answer within a week. Once a fix is released, the advisory is
published with credit to you, unless you prefer otherwise.

## Scope

FluidX reads files that may come from other people: scenes and prefabs (JSON), meshes (OBJ, STL, glTF, GLB),
replays (`.fxrec`) and checkpoints. These are the main attack surface. A crash, hang, out-of-memory or memory error
caused by a crafted file is a security bug. The parsers enforce size limits and validate their input, and the test
suite runs under AddressSanitizer, UndefinedBehaviorSanitizer and ThreadSanitizer.

Out of scope: a scene that is valid but expensive to simulate, such as a very fine resolution. FluidX warns about
these but runs them as asked.
