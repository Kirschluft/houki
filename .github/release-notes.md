Pick the archive for your system, check that its SHA-256 matches the one
shown next to it below, and unpack it. The program inside runs as it is,
with nothing else to install.
The [README](https://github.com/Kirschluft/houki#install) explains the
first steps, and the [changelog](https://github.com/Kirschluft/houki/blob/main/CHANGELOG.md)
lists what changed.

| System | Archive |
|---|---|
| Linux, x86_64 | `houki-{version}-linux-x86_64.tar.gz` |
| Linux, arm64 | `houki-{version}-linux-arm64.tar.gz` |
| macOS, Apple silicon | `houki-{version}-macos-arm64.tar.gz` |
| macOS, Intel | `houki-{version}-macos-x86_64.tar.gz` |
| Windows, x86_64 | `houki-{version}-windows-x86_64.zip` |
| Windows, arm64 | `houki-{version}-windows-arm64.zip` |

The Linux builds are linked statically: they need no system libraries and
run on any distribution, old ones and Alpine included.
On macOS, a program downloaded with a browser may first need
`xattr -d com.apple.quarantine houki`.
