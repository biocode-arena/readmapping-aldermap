#!/bin/sh
set -eu
tool_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
if [ ! -x "$tool_dir/aldermap" ]; then
    "$tool_dir/build.sh"
fi
exec "$tool_dir/aldermap" "$@"
