# Archive provenance

The source is the file provided in the Review Reassurance conversation. The chat preview copy and the same-named OneDrive copy had identical SHA-256 hashes.

| Item | Value |
| --- | --- |
| Original upload | [WPT 1042026 further development by hyunmin (2).zip](WPT%201042026%20further%20development%20by%20hyunmin%20%282%29.zip) |
| ZIP size | 39,403,067 bytes |
| ZIP SHA-256 | `d9379ed19f75a76999f93037e74218c3296d1770287c20bca81ba8ac506101e4` |
| Extracted files | 50 entries, totaling 41,023,453 bytes |
| Member inventory | [archive-manifest.tsv](archive-manifest.tsv) with the original ZIP path, repository path, size, and SHA-256 for each file |

The ZIP's outer directory `WPT 1042026 further development by hyunmin/` maps to `baseline/`. All paths inside that directory are preserved. The original ZIP retains its directory entries, timestamps, and other ZIP metadata. The three nested ZIPs remain intact in the browsable copy as well.

You can verify the upload using `Get-FileHash -Algorithm SHA256` in PowerShell or `sha256sum` on Linux. Compare a browsed file's SHA-256 against its repository path in the manifest. Git attributes keep line-ending and encoding conversions from altering those bytes.
