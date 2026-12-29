#!/usr/bin/env bash

# This should be sourced by other test scripts: die if not
if [ -z "$THIS_SCRIPT_DIR" ]; then
    echo "ERROR: test_functions.sh should be sourced by other test scripts"
    exit 1
fi
NUM=0
FAIL=0
DEB_BIN=$(readlink -f "${THIS_SCRIPT_DIR}/../target/debug/${THIS_SCRIPT_NAME}")
TEST_FORMAT=${1:-}

function test_passed {
    NUM=$((NUM+1))
    if [[ "$TEST_FORMAT" == --tap ]]; then
        printf 'ok %d - %s\n' "$NUM" "$1"
    else
        echo -e "${GREEN}OK${NC}\t$NUM: $1${2:-}"
    fi
}

function test_failed {
    NUM=$((NUM+1))
    FAIL=$((FAIL+1))
    if [[ "$TEST_FORMAT" == --tap ]]; then
        printf 'not ok %d - %s\n' "$NUM" "$1"
        if [[ $# -gt 1 ]]; then
            printf '# Got: %q\n# %s: %q\n' "$2" "$3" "$4"
        fi
    else
        echo -e "${RED}FAIL${NC}\t$NUM: $1"
        if [[ $# -gt 1 ]]; then
            echo -e "\tGot: $2"
            echo -e "\t$3: $4"
        fi
    fi
}

function test {
    if [ "$2" ]; then
        test_passed "$1"
    else
        test_failed "$1"
    fi
}

function equal {
    local got="$1"
    local expected="$2"
    local msg="$3"
    if [ "$got" == "$expected" ]; then
        test_passed "$msg" " [$got]"
    else
        test_failed "$msg" "$got" "Expected" "$expected"
    fi
}

function different {
    local got="$1"
    local expected="$2"
    local msg="$3"
    if [ "$got" != "$expected" ]; then
        test_passed "$msg" " [$got != $expected]"
    else
        test_failed "$msg" "$got" "equals to" "$expected"
    fi
}

function getmd5 {
    # use md5sum on Linux, md5 on OSX
    if [ "$(uname)" == "Darwin" ]; then
        md5 -q "$1"
    else
        md5sum "$1" | cut -f 1 -d " "
    fi
}
function done_testing {
    if [[ "$TEST_FORMAT" == --tap ]]; then
        echo "1..$NUM"
        exit "$((FAIL > 0))"
    fi
    if [ -e "$TEST_TMP_FILE" ]; then
        rm "$TEST_TMP_FILE"
    fi
    if [ "$FAIL" -eq 0 ]; then
        echo -e "${GREEN}OK!${NC}\tAll $NUM tests passed${NC}"
        exit 0
    else
        echo -e "${RED}$FAIL/$NUM errors${NC}\ttests failed${NC}"
        exit 1
    fi
}

# TAP scripts declare their own tests and only need the debug build.
if [[ "$TEST_FORMAT" == --tap ]]; then
    echo "TAP version 13"
    return 0
fi

TEST_TMP_FILE=$(mktemp)
RED='\033[0;31m'
GREEN='\033[0;32m'
NC='\033[0m' # No Color
BIN=$(readlink -f "${THIS_SCRIPT_DIR}/../target/release/${THIS_SCRIPT_NAME}")
echo -e " *** ${GREEN}Testing $THIS_SCRIPT_NAME${NC} (test: $TEST_TMP_FILE)*** "

test "Release binary $BIN" "-e $BIN"
test "Release debug $DEB_BIN" "-e $DEB_BIN"
test "Release binary --help" "$DEB_BIN --help"
test "Debug binary --help" "$DEB_BIN --help"

test "Release binary --version" "$DEB_BIN --version"
test "Debug binary --version" "$DEB_BIN --version"
