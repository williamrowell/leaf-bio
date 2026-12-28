# Releasing

1. Set the same new version in `Cargo.toml` and `extension/extension.toml`, run `./build.sh` to update `Cargo.lock`, and add the changes to `CHANGELOG.md`.
2. Commit, then tag and push: `git tag v0.1.0 && git push origin main v0.1.0`.
3. The Release workflow builds and tests the programs and makes a draft release. Check it and publish it.
4. To list it in Leaf's catalog, open a pull request to [Leaf](https://github.com/DeepanshuMishraa/leaf) that puts `extension.toml` and `listing.toml` from the release in `extensions/community/bio/`. Run `python3 -I .github/extension-catalog.py` there first.

Leaf pins the size and SHA-256 of each program, so never replace the files of a published release. Make a new version instead. The `author` and the repository address can't change once the extension is listed.
