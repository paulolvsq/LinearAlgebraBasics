#!/bin/bash
# Runs the tests and compares their output (stdout + stderr) with the
# references stored in expected/.
#
#   ./run_tests.sh TEST_a TEST_b ...           run and compare
#   ./run_tests.sh --update TEST_a TEST_b ...  (re)record the references
#
# NO_REFERENCE: list of tests whose output is not reproducible
# (a test skipped on some machines, for instance); only their exit code is checked.
# The end-of-line characters are not compared: Windows programs end lines with CR LF.
# TEST_TIMEOUT: seconds a test may run before it is killed (default 60).

EXPECTED_DIR=expected
RESULTS_DIR=results
TIMEOUT=${TEST_TIMEOUT:-60}

UPDATE=0
if [ "$1" = "--update" ]; then
    UPDATE=1
    shift
fi

TOTAL=$#
if [ "$TOTAL" -eq 0 ]; then
    echo "Usage: $0 [--update] TEST..." >&2
    exit 2
fi

mkdir -p "$EXPECTED_DIR" "$RESULTS_DIR"

# Colors and in-place line updates only when writing to a terminal.
if [ -t 1 ]; then
    GREEN=$'\033[32m'; RED=$'\033[31m'; YELLOW=$'\033[33m'; BOLD=$'\033[1m'; RESET=$'\033[0m'
    CLEAR_LINE=$'\r\033[K'
else
    GREEN=; RED=; YELLOW=; BOLD=; RESET=; CLEAR_LINE=
fi

is_unchecked() {
    case " $NO_REFERENCE " in
        *" $1 "*) return 0 ;;
        *)        return 1 ;;
    esac
}

# Describes a non-zero exit code.
describe_exit() {
    if [ "$1" -eq 142 ]; then
        echo "timed out after ${TIMEOUT} s"
    elif [ "$1" -gt 128 ]; then
        echo "crashed, signal $(( $1 - 128 ))"
    else
        echo "exit code $1"
    fi
}

INDEX=0
PASSED=0
FAILED_TESTS=()
WIDTH=${#TOTAL}

for test in "$@"; do
    INDEX=$((INDEX + 1))
    prefix=$(printf "[%${WIDTH}d/%d]" "$INDEX" "$TOTAL")
    actual="$RESULTS_DIR/$test.out"
    expected="$EXPECTED_DIR/$test.txt"

    [ -t 1 ] && printf "%s %s ..." "$prefix" "$test"

    # The redirected group stops bash from printing "Trace/BPT trap" on a crash.
    # perl's alarm kills a test that hangs (SIGALRM, exit code 142); macOS has no timeout(1).
    { perl -e 'alarm shift; exec @ARGV' "$TIMEOUT" ./"$test" > "$actual" 2>&1; } 2>/dev/null
    rc=$?

    if [ "$UPDATE" -eq 1 ]; then
        if [ "$rc" -ne 0 ]; then
            status="${RED}NOT RECORDED${RESET} ($(describe_exit $rc))"
            FAILED_TESTS+=("$test")
        elif is_unchecked "$test"; then
            status="${YELLOW}SKIPPED${RESET} (no reference)"
            PASSED=$((PASSED + 1))
        else
            cp "$actual" "$expected"
            status="${GREEN}RECORDED${RESET}"
            PASSED=$((PASSED + 1))
        fi
    elif [ "$rc" -ne 0 ]; then
        status="${RED}FAILED${RESET} ($(describe_exit $rc))"
        FAILED_TESTS+=("$test")
    elif is_unchecked "$test"; then
        status="${GREEN}OK${RESET} (exit code only)"
        PASSED=$((PASSED + 1))
    elif [ ! -f "$expected" ]; then
        status="${RED}FAILED${RESET} (no reference)"
        FAILED_TESTS+=("$test")
    elif diff -q --strip-trailing-cr "$expected" "$actual" > /dev/null; then
        status="${GREEN}OK${RESET}"
        PASSED=$((PASSED + 1))
    else
        status="${RED}FAILED${RESET} (output differs)"
        FAILED_TESTS+=("$test")
    fi

    printf "%s%s %-40s %s\n" "$CLEAR_LINE" "$prefix" "$test" "$status"
done

echo
echo "${BOLD}=================== REPORT ====================${RESET}"
if [ "$UPDATE" -eq 1 ]; then
    echo "$TOTAL/$TOTAL tests run, $PASSED/$TOTAL processed"
else
    echo "$TOTAL/$TOTAL tests run, $PASSED/$TOTAL passed"
fi

if [ ${#FAILED_TESTS[@]} -eq 0 ]; then
    echo "${GREEN}All good.${RESET}"
    exit 0
fi

echo "${RED}Failed: ${FAILED_TESTS[*]}${RESET}"

if [ "$UPDATE" -eq 0 ]; then
    for test in "${FAILED_TESTS[@]}"; do
        if [ -f "$EXPECTED_DIR/$test.txt" ]; then
            echo
            echo "${BOLD}--- $test: differences (expected / actual) ---${RESET}"
            diff -u --strip-trailing-cr "$EXPECTED_DIR/$test.txt" "$RESULTS_DIR/$test.out" | sed -n '3,22p'
        fi
    done
    echo
    echo "Full outputs in tests/$RESULTS_DIR/."
    echo "If a new output is correct: make -C tests references"
    exit 1
fi
# In --update mode, a crashed test is reported but does not fail the run.
exit 0
