#!/bin/sh
# Builds leaf-bio and puts it beside its manifest, ready to install.
set -e
cd "$(dirname "$0")"
cargo build --release
cp target/release/leaf-bio extension/leaf-bio
leaf extension check ./extension
