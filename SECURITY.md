# Security policy — research prototype

Use Fluid Lab on loopback only. Do not expose the built-in HTTP server through a reverse proxy, tunnel, container port publish, or shared network. It is a single-user local research interface, not an authenticated multi-user service. A local process can make requests; loopback is not an authentication mechanism. Do not enter secrets or sensitive measurements into exported evidence bundles.

The application accepts bounded JSON and declared CSV inputs, rejects unexpected schemas and duplicate JSON keys, and uses explicit local paths rather than remote URL retrieval. Workspace requests require the exact local Host and POST Origin and content type; a restrictive CSP prevents remote asset loads. Limits are not a denial-of-service proof. Never execute untrusted repository checkouts: the pinned upstream adapters execute Python in a separate interpreter, not a sandbox. Git revision/source checks and hashes are not signature verification or source authentication.

Only a reviewed release should be distributed. Before public release, review dependency advisories, GitHub Actions references, package hashes and provenance, license notices, browser security, and upstream imports. The candidate's selected dependency versions are not a vulnerability clearance or hash-locked environment. No supported production security baseline or response SLA is established.

Report suspected vulnerabilities privately using the repository's security reporting feature if enabled, or contact the maintainer privately without posting exploit details in a public issue. Include affected revision, platform, minimal reproducer and impact; avoid sending sensitive datasets.
