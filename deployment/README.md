# Container rebuild scope

The exact accepted UI49 immutable image and command are recorded in the release manifest. The tested deployment uses the preserved response1 image plus the supplied presentation overlay. The source-template Dockerfile and original AMD64 hash lock are preserved separately; requirements-linux-ui49.txt records actual installed versions. Obtain the locked wheels into deployment/wheelhouse before using that template. Compare versions with the UI49 installed list; do not claim an untested fresh build is identical. The independently authorized SHA-pinned catalog is supplied at runtime, not embedded in the public software.

A clean full source-template image rebuild and complete source-to-Atlas reconstruction have not been executed in this finalization. The deployed immutable candidate image and 21 job tests inside it were verified. This limitation is separate from the tested wheel/R source installations.
