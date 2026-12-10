# denoiser - build, test and report targets. Everything runs on this machine;
# only the targets given REMOTE=host use a second one.
#
#   make               build the program            -> build/denoiser
#   make test          build and run the unit tests -> build/run_tests
#   make reference     build the original, unchanged filter -> build/denoiser_reference
#                      and its one-worker variant          -> build/denoiser_reference_1w
#   make bruteforce    build the slow definition-based filter -> build/denoiser_bruteforce
#   make report        build a report with latexmk -> latex/<name>.pdf
#                      (REPORT=submittal by default, REPORT=phase1 for the
#                      phase 1 report; auxiliary files go to build/latex/)
#   make check-tools   show which of the needed tools are found
#   make clean         remove all build output
#   make remote-test REMOTE=host  run the tests of the last commit on host
#   make help          list the targets
#
# Options (append to the command, e.g. "make test SANITIZE=1"):
#   SANITIZE=1   build with address and undefined-behaviour checks into
#                build-san/ (Linux only; MinGW on Windows has no sanitizers)
#   CXX=...      the C++ compiler (default g++; it needs OpenMP, so on macOS
#                use Homebrew GCC, e.g. CXX=g++-14)
#   REMOTE=host  SSH host for remote-test, and for report to build there
#                instead of here; REMOTE_DIR is the clone's folder on it
#                (default: denoiser in the home folder)
#
# On Windows make needs the Unix tools of Git for Windows (sh, mkdir, rm, cp)
# on the PATH; it works from Git Bash and from PowerShell.

# g++ unless CXX is given on the command line or in the environment.
ifeq ($(origin CXX),default)
  CXX := g++
endif
# No -march=native and no -ffast-math: results must be comparable between
# machines (docs/log.md section 1.4).
CXXFLAGS := -O2 -std=c++17 -Wall -Wextra -Iinclude
OPENMP   := -fopenmp
BUILD    := build

ifeq ($(SANITIZE),1)
  CXXFLAGS += -g -fno-omit-frame-pointer -fsanitize=address,undefined
  BUILD    := build-san
endif

# Windows: programs end in .exe, and the compiler's runtime libraries are
# linked into the program (-static). Otherwise the program picks up whichever
# libstdc++ DLL comes first on the PATH; Git for Windows ships an older one,
# and the program then fails to start.
ifeq ($(OS),Windows_NT)
  EXE     := .exe
  LDFLAGS := -static
else
  EXE     :=
  LDFLAGS :=
endif

# Optional second machine, only for "make remote-test" and "make report
# REMOTE=host": an SSH host (e.g. an alias from ~/.ssh/config) and the folder of
# the repository's clone there. Empty by default: nothing uses SSH.
REMOTE     ?=
REMOTE_DIR ?= denoiser

# Library code: everything in src/ except the command-line entry point.
LIB_SRC  := $(filter-out src/main.cpp,$(wildcard src/*.cpp))
TEST_SRC := $(wildcard tests/*.cpp)

LIB_OBJ  := $(LIB_SRC:%.cpp=$(BUILD)/%.o)
MAIN_OBJ := $(BUILD)/src/main.o
TEST_OBJ := $(TEST_SRC:%.cpp=$(BUILD)/%.o)

PROGRAM  := $(BUILD)/denoiser$(EXE)
TESTS    := $(BUILD)/run_tests$(EXE)

.PHONY: all test reference bruteforce clean remote-test report check-tools help

all: $(PROGRAM)

$(PROGRAM): $(MAIN_OBJ) $(LIB_OBJ)
	$(CXX) $(CXXFLAGS) $(OPENMP) $^ $(LDFLAGS) -o $@

$(TESTS): $(TEST_OBJ) $(LIB_OBJ)
	$(CXX) $(CXXFLAGS) $(OPENMP) $^ $(LDFLAGS) -o $@

# Tests run from the repository root so that they find tests/data/.
test: $(TESTS)
	./$(TESTS)

# One rule for every object file. -MMD -MP writes a .d file listing the headers
# each object depends on, so a changed header rebuilds what uses it.
$(BUILD)/%.o: %.cpp
	@mkdir -p $(dir $@)
	$(CXX) $(CXXFLAGS) $(OPENMP) -Ithird_party -MMD -MP -c $< -o $@

-include $(LIB_OBJ:.o=.d) $(MAIN_OBJ:.o=.d) $(TEST_OBJ:.o=.d)

# The original filter, compiled without any change to its source. It needs
# C++20 and uses std::thread. The source is local reference material that is
# not in git (docs/log.md section 1.3); the target fails if the file is absent.
#
# Two programs are built from the same source:
#   denoiser_reference     as the author built it: (processors - 1) workers;
#                          the result differs slightly from run to run
#   denoiser_reference_1w  one worker (tests/reference/one_worker.cpp replaces
#                          the processor count); the result is repeatable
REFERENCE_SRC := ORIGINAL_CODE/denoiserVersionA.cpp
REFERENCE     := $(BUILD)/denoiser_reference$(EXE)
REFERENCE_1W  := $(BUILD)/denoiser_reference_1w$(EXE)
REFERENCE_CXX := $(CXX) -O2 -std=c++20

# With the static runtime on Windows the linker must be told that the
# replacement of the processor count is intended.
ifeq ($(OS),Windows_NT)
  ONE_WORKER_LDFLAGS := -Wl,--allow-multiple-definition
else
  ONE_WORKER_LDFLAGS :=
endif

reference: $(REFERENCE) $(REFERENCE_1W)

$(REFERENCE): $(REFERENCE_SRC)
	@mkdir -p $(BUILD)
	$(REFERENCE_CXX) $^ $(LDFLAGS) -pthread -o $@

$(REFERENCE_1W): $(REFERENCE_SRC) tests/reference/one_worker.cpp
	@mkdir -p $(BUILD)
	$(REFERENCE_CXX) $^ $(LDFLAGS) $(ONE_WORKER_LDFLAGS) -pthread -o $@

# The brute-force filter (src/nlm_bruteforce.cpp) behind the command line of
# the original program, so that tests/reference/run_reference.py can run it.
BRUTEFORCE := $(BUILD)/denoiser_bruteforce$(EXE)

bruteforce: $(BRUTEFORCE)

$(BRUTEFORCE): $(BUILD)/tests/reference/bruteforce_main.o $(LIB_OBJ)
	$(CXX) $(CXXFLAGS) $(OPENMP) $^ $(LDFLAGS) -o $@

-include $(BUILD)/tests/reference/bruteforce_main.d

clean:
	rm -rf build build-san

# Sends the last commit (HEAD) to the clone on REMOTE as branch "remote-test",
# checks it out there and runs the tests. Uncommitted changes are not sent.
# Nothing is pushed to GitHub. REMOTE must be given, e.g.
# "make remote-test REMOTE=myserver"; the clone must exist on it.
remote-test:
ifeq ($(REMOTE),)
	@echo "make remote-test needs REMOTE=host (an SSH host with a clone in REMOTE_DIR)"; exit 1
endif
	git push --force $(REMOTE):$(REMOTE_DIR) HEAD:refs/heads/remote-test
	ssh $(REMOTE) "cd $(REMOTE_DIR) && git checkout --quiet --force --detach remote-test && make test"

# Builds a report with latexmk. latexmk runs in latex/, writes its auxiliary
# files to build/latex/ and the PDF is copied to latex/<name>.pdf. Needs a TeX
# distribution with latexmk and Perl (TeX Live, or MiKTeX on Windows);
# latex/latexmkrc adds the nomenclature step.
#
# With REMOTE=host the report is built on that machine instead: the working
# tree's latex/ folder (uncommitted changes included) is sent into
# build/latex/ of the clone there, so the clone's own files are not touched,
# and the PDF comes back into latex/.
REPORT := submittal
LATEXMK := latexmk -pdf -interaction=nonstopmode -halt-on-error

report:
ifeq ($(REMOTE),)
	@mkdir -p $(BUILD)/latex
	cd latex && $(LATEXMK) -outdir=../$(BUILD)/latex $(REPORT).tex > ../$(BUILD)/latex/latexmk.out 2>&1 || (tail -40 ../$(BUILD)/latex/latexmk.out; exit 1)
	cp $(BUILD)/latex/$(REPORT).pdf latex/$(REPORT).pdf
	@echo "latex/$(REPORT).pdf"
else
	tar -cf - --exclude=latex/2024_report latex | ssh $(REMOTE) "rm -rf $(REMOTE_DIR)/build/latex && mkdir -p $(REMOTE_DIR)/build/latex && tar -xf - -C $(REMOTE_DIR)/build/latex"
	ssh $(REMOTE) "cd $(REMOTE_DIR)/build/latex/latex && $(LATEXMK) $(REPORT).tex > latexmk.out 2>&1 || (tail -40 latexmk.out; exit 1)"
	ssh $(REMOTE) "cat $(REMOTE_DIR)/build/latex/latex/$(REPORT).pdf" > latex/$(REPORT).pdf
endif

# Which of the tools the targets need are on the PATH. Only the compiler with
# OpenMP and make are needed for the program and the tests.
check-tools:
	@printf '%-10s' "$(CXX):"; if echo 'int main(){}' | $(CXX) -x c++ -fopenmp - -o $(BUILD)-check-tools.tmp >/dev/null 2>&1; then echo "found, with OpenMP"; else echo "MISSING or without OpenMP (program, tests)"; fi; rm -f $(BUILD)-check-tools.tmp $(BUILD)-check-tools.tmp.exe
	@for tool in python3 python latexmk perl; do printf '%-10s' "$$tool:"; if command -v $$tool >/dev/null 2>&1; then echo found; else echo "not found"; fi; done
	@echo "python3 or python: the scripts in run/; latexmk and perl: make report"

help:
	@sed -n '1,/^$$/p' makefile
