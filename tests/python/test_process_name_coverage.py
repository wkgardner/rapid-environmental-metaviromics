"""Every process is covered by the lookups that are keyed on its name.

Three places key on a literal process name, and a miss in any of them returns "nothing" instead of
failing: write_run_metadata.py drops the step from run_metadata.yaml, and a `withName:` selector
that matches no process leaves that process with no container and no resource request. Adding
REFERENCE_FILTER_CRAM and PREPARE_CRAM_READS missed all three and nothing complained, so uCRAM runs
produced metadata with no reference_filter block and only worked under a local `-c` overlay.

These are static reads of files already in the tree, so they cost milliseconds and need no run.
"""

import re
from pathlib import Path

import pytest

import write_run_metadata

REPOSITORY_ROOT = Path(__file__).parents[2]
MODULES_DIRECTORY = REPOSITORY_ROOT / "modules" / "local"
OSPOOL_CONFIG = REPOSITORY_ROOT / "ospool-local" / "ospool.config"

# Processes that emit a tool version but are deliberately not pipeline steps: they prepare input
# rather than analyze it, so STEPS_IN_ORDER has no slot for them. Adding a process here is a
# decision; leaving it out of both this list and STEP_BY_PROCESS is the bug these tests catch.
PROCESSES_THAT_ARE_NOT_STEPS = {
    "FETCH_SRA_READS",
    "PREPARE_CRAM_READS",
    "PREPARE_READS",
}


def processes_in(module_file: Path) -> list[str]:
    return re.findall(r"^process\s+(\w+)", module_file.read_text(), re.MULTILINE)


def all_declared_processes() -> dict[str, Path]:
    """Every process the pipeline declares, by name, with the module that declares it."""
    return {
        process_name: module_file
        for module_file in sorted(MODULES_DIRECTORY.rglob("main.nf"))
        for process_name in processes_in(module_file)
    }


def processes_emitting_versions() -> set[str]:
    return {
        process_name
        for module_file in sorted(MODULES_DIRECTORY.rglob("main.nf"))
        if "versions.yml" in module_file.read_text()
        for process_name in processes_in(module_file)
    }


def tool_keys_emitted_by(module_file: Path) -> list[str]:
    """The tool names in a module's versions.yml heredoc, in the order it writes them."""
    heredoc = re.search(r"cat <<-END_VERSIONS > versions\.yml(.*?)END_VERSIONS", module_file.read_text(), re.S)
    return re.findall(r"^\s+([a-z0-9_-]+):", heredoc.group(1), re.MULTILINE) if heredoc else []


def selectors_assigning_container(config_file: Path) -> list[str]:
    """Every `withName:` pattern whose body sets a container."""
    blocks = re.findall(r"withName:\s*'([^']+)'\s*\{(.*?)\n    \}", config_file.read_text(), re.S)
    return [pattern for pattern, body in blocks if re.search(r"^\s+container\s*=", body, re.MULTILINE)]


def matches_any(process_name: str, patterns: list[str]) -> bool:
    """Nextflow's withName: is a full-pattern match, so each alternative must match end to end."""
    return any(
        re.fullmatch(alternative, process_name)
        for pattern in patterns
        for alternative in pattern.split("|")
    )


def test_every_versions_emitting_process_maps_to_a_step_or_is_declared_not_a_step():
    mapped = set(write_run_metadata.STEP_BY_PROCESS)
    unaccounted = sorted(processes_emitting_versions() - mapped - PROCESSES_THAT_ARE_NOT_STEPS)

    assert not unaccounted, (
        f"{unaccounted} emit versions.yml but are in neither STEP_BY_PROCESS nor "
        f"PROCESSES_THAT_ARE_NOT_STEPS, so their tool version is silently dropped from "
        f"run_metadata.yaml. Add each to one or the other."
    )


def test_every_mapped_step_names_a_tool_the_process_actually_emits():
    """The primary tool has to be named, because a process can emit more than one."""
    declared = all_declared_processes()

    for process_name, (step, primary_tool) in write_run_metadata.STEP_BY_PROCESS.items():
        assert process_name in declared, f"{process_name} is mapped to {step} but no module declares it"
        emitted = tool_keys_emitted_by(declared[process_name])
        assert primary_tool in emitted, (
            f"{process_name} is recorded as {primary_tool!r} but its versions.yml emits {emitted}"
        )


def test_every_mapped_step_is_a_step_the_metadata_writer_reports():
    reported = set(write_run_metadata.STEPS_IN_ORDER)
    mapped = {step for step, _ in write_run_metadata.STEP_BY_PROCESS.values()}

    assert mapped <= reported, f"{sorted(mapped - reported)} are mapped but absent from STEPS_IN_ORDER"


@pytest.mark.skipif(not OSPOOL_CONFIG.exists(), reason="ospool-local/ospool.config is not in this tree")
def test_every_process_matches_an_ospool_selector_that_assigns_a_container():
    """On OSPool nothing is on PATH, so a process with no container cannot run at all."""
    patterns = selectors_assigning_container(OSPOOL_CONFIG)
    uncovered = sorted(name for name in all_declared_processes() if not matches_any(name, patterns))

    assert not uncovered, (
        f"{uncovered} match no withName: selector in {OSPOOL_CONFIG.name} that sets a container, so "
        f"they would be dispatched with none. Remember withName: is a full-pattern match: "
        f"'REFERENCE_FILTER' does not cover 'REFERENCE_FILTER_CRAM'."
    )
