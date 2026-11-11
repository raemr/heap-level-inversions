#!/bin/sh
# Compatibility for commands cited in the existing manuscript.
set -eu
exec sh "$(dirname "$0")/../inversions/paper/build.sh"
