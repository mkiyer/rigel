"""Build system, packaging recipe, CI wheel workflow, and release script checks."""

from __future__ import annotations

import json
import os
import pathlib
import re
import shlex
import shutil
import stat
import subprocess
import sys
import tomllib

import pytest
import yaml

ROOT = pathlib.Path(__file__).resolve().parents[1]
PYPROJECT = ROOT / "pyproject.toml"
CMAKE_FILE = ROOT / "CMakeLists.txt"
CONDA_META = ROOT / "conda" / "meta.yaml"
CONDA_BUILD_SH = ROOT / "conda" / "build.sh"
THIRD_PARTY_NOTICES = ROOT / "THIRD_PARTY_NOTICES.txt"
CI_WORKFLOW = ROOT / ".github" / "workflows" / "ci.yml"
PUBLISH_WORKFLOW = ROOT / ".github" / "workflows" / "publish.yml"
RELEASE_SH = ROOT / "scripts" / "publishing" / "release.sh"
POST_RELEASE_SH = ROOT / "scripts" / "publishing" / "post_release.sh"
CONDA_PUBLISH_SH = ROOT / "scripts" / "publishing" / "conda_publish.sh"

_checkout_only = pytest.mark.skipif(
    not PUBLISH_WORKFLOW.exists(),
    reason="checkout-only: .github/ is excluded from the source distribution",
)

HTSLIB_1_21_SHA256 = "84b510e735f4963641f26fd88c8abdee81ff4cb62168310ae716636aac0f1823"


def _load_conda_meta() -> dict:
    """Parse conda/meta.yaml after substituting Jinja expressions with placeholders."""
    lines = []
    for line in CONDA_META.read_text().splitlines():
        stripped = line.strip()
        if stripped.startswith("{%") and stripped.endswith("%}"):
            continue
        rendered = re.sub(r"\{\{[^}]+\}\}", "placeholder", line)
        lines.append(rendered)
    return yaml.safe_load("\n".join(lines))


def _pkg_names(entries: list[str]) -> set[str]:
    return {entry.split()[0] for entry in entries}


def _write_executable(path: pathlib.Path, content: str) -> None:
    path.write_text(content)
    path.chmod(path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)


def _git(cwd: pathlib.Path, *args: str) -> None:
    subprocess.run(
        ["git", *args],
        cwd=cwd,
        check=True,
        capture_output=True,
        text=True,
    )


def _init_git_repo(repo: pathlib.Path, *, branch: str = "main") -> None:
    repo.mkdir(parents=True, exist_ok=True)
    _git(repo, "init", "-b", branch)
    _git(repo, "config", "user.email", "test@example.com")
    _git(repo, "config", "user.name", "Test User")


# ---------------------------------------------------------------------------
# CMakeLists.txt
# ---------------------------------------------------------------------------


def test_cmake_links_threads_for_all_extensions():
    text = CMAKE_FILE.read_text()
    assert "find_package(Threads REQUIRED)" in text

    fn_match = re.search(
        r"function\(rigel_extension\b.*?\n(.*?)endfunction\(\)",
        text,
        flags=re.DOTALL,
    )
    assert fn_match is not None
    assert "target_link_libraries(${name} PRIVATE Threads::Threads)" in fn_match.group(1)


def test_cmake_gates_fp_flags_behind_non_debug_and_avoids_ffast_math():
    text = CMAKE_FILE.read_text()

    # -ffast-math must not appear as an active compiler flag (only comments may mention it).
    code_lines = [line for line in text.splitlines() if not line.lstrip().startswith("#")]
    code = "\n".join(code_lines)
    assert "-ffast-math" not in code
    assert "-freciprocal-math" not in code
    assert "-fapprox-func" not in code

    # Generator expressions apply to the actual configuration, including multi-config builds.
    assert '"$<$<CONFIG:Release>:-fno-math-errno;-fno-trapping-math>"' in code
    assert "INTERPROCEDURAL_OPTIMIZATION_RELEASE TRUE" in code


def test_cmake_htslib_discovery_order_and_static_rejection():
    text = CMAKE_FILE.read_text()
    code = "\n".join(line for line in text.splitlines() if not line.lstrip().startswith("#"))

    idx_prefix = code.index("ENV{PREFIX}")
    idx_conda = code.index("ENV{CONDA_PREFIX}")
    idx_pkgcfg = code.index("pkg_check_modules(PC_HTSLIB QUIET htslib)")
    idx_find_path = code.index("find_path(HTSLIB_INCLUDE_DIR")
    idx_find_lib = code.index("find_library(HTSLIB_LIBRARY")

    assert idx_prefix < idx_conda < idx_pkgcfg < idx_find_path < idx_find_lib
    assert "htslib/hts.h" in code[idx_find_path:idx_find_lib]
    assert "${CMAKE_SHARED_LIBRARY_PREFIX}hts${CMAKE_SHARED_LIBRARY_SUFFIX}" in code[idx_find_lib:]
    assert "PC_HTSLIB_LINK_LIBRARIES" in code[idx_pkgcfg:idx_find_path]

    # Prefix macro must only match shared libraries (not silent static libhts.a).
    macro_match = re.search(
        r"macro\(_find_htslib_in_prefix\b.*?\n(.*?)endmacro\(\)",
        code,
        flags=re.DOTALL,
    )
    assert macro_match is not None
    assert "libhts.a" not in macro_match.group(1)
    assert "libhts.dylib" in macro_match.group(1)
    assert "libhts.so" in macro_match.group(1)

    # find_library fallback must reject a static .a archive with a clear fatal error.
    assert 'HTSLIB_LIBRARY MATCHES "\\\\.a$"' in code[idx_find_lib:]


# ---------------------------------------------------------------------------
# conda/meta.yaml & THIRD_PARTY_NOTICES.txt
# ---------------------------------------------------------------------------


def test_conda_meta_host_deps_exclude_numpy_and_htslib_transitives():
    meta = _load_conda_meta()
    host = _pkg_names(meta["requirements"]["host"])

    for required in ("python", "pip", "scikit-build-core", "nanobind", "htslib"):
        assert required in host

    forbidden = {"numpy", "zlib", "libcurl", "openssl", "bzip2", "xz", "libdeflate"}
    assert host.isdisjoint(forbidden), f"Unexpected host deps: {sorted(host & forbidden)}"


def test_conda_meta_includes_third_party_notices_license_file():
    meta = _load_conda_meta()
    license_files = meta["about"]["license_file"]
    if isinstance(license_files, str):
        license_files = [license_files]

    assert "LICENSE" in license_files
    assert "THIRD_PARTY_NOTICES.txt" in license_files
    for name in license_files:
        assert (ROOT / name).is_file(), f"Missing license file at repo root: {name}"

    notices = THIRD_PARTY_NOTICES.read_text()
    libdeflate_line = next(
        line for line in notices.splitlines() if line.startswith("- libdeflate ")
    )
    assert "bundled in the wheels" in libdeflate_line
    assert "macOS wheels" not in libdeflate_line


def test_conda_meta_matches_pyproject_version_and_runtime_deps():
    pyproject = tomllib.loads(PYPROJECT.read_text())
    meta_text = CONDA_META.read_text()
    meta = _load_conda_meta()

    version_match = re.search(r'\{%\s*set\s+version\s*=\s*"([^"]+)"\s*%\}', meta_text)
    assert version_match is not None
    assert version_match.group(1) == pyproject["project"]["version"]

    def _norm(spec: str) -> str:
        return re.sub(r"\s+", "", spec).lower()

    pyproject_deps = {_norm(d) for d in pyproject["project"]["dependencies"]}
    conda_run = {_norm(d) for d in meta["requirements"]["run"]}
    assert pyproject_deps <= conda_run, (
        f"conda/meta.yaml missing runtime deps from pyproject.toml: {sorted(pyproject_deps - conda_run)}"
    )
    assert _norm(f"python{pyproject['project']['requires-python']}") in conda_run
    assert {"rigel", "rigel.native", "rigel.calibration"} <= set(meta["test"]["imports"])
    assert "rigel --version" in meta["test"]["commands"]


# ---------------------------------------------------------------------------
# .github/workflows/ci.yml & publish.yml
# ---------------------------------------------------------------------------


@_checkout_only
def test_ci_workflow_installs_ninja_and_runs_ruff():
    workflow = yaml.safe_load(CI_WORKFLOW.read_text())
    steps = workflow["jobs"]["test"]["steps"]
    runs = "\n".join(s.get("run", "") for s in steps)
    assert "ninja" in runs
    assert "ruff check" in runs
    assert "ruff format --check" in runs


@_checkout_only
def test_publish_workflow_verifies_tag_matches_pyproject_version():
    workflow = yaml.safe_load(PUBLISH_WORKFLOW.read_text())
    steps = workflow["jobs"]["sdist"]["steps"]
    verify = next(
        (
            s
            for s in steps
            if "pyproject.toml" in s.get("run", "") and "GITHUB_REF_NAME" in s.get("run", "")
        ),
        None,
    )
    assert verify is not None
    assert "refs/tags/v" in verify.get("if", "")


@_checkout_only
def test_publish_workflow_linux_htslib_verifies_sha256_and_enables_libdeflate():
    workflow = yaml.safe_load(PUBLISH_WORKFLOW.read_text())
    steps = workflow["jobs"]["wheels"]["steps"]
    cibw_step = next(s for s in steps if s.get("name") == "Build wheels")
    before_linux = cibw_step["env"]["CIBW_BEFORE_ALL_LINUX"]

    # EPEL must be installed in a separate preceding command before libdeflate-devel.
    assert re.search(
        r"yum\s+install\s+-y\s+epel-release\s*&&\s*yum\s+install\s+-y\b[^\n&]*\blibdeflate-devel\b",
        before_linux,
    )
    assert "--with-libdeflate" in before_linux

    # Must download with curl fail flag (not piped directly into tar) and verify SHA-256.
    assert re.search(r"curl\s+-[A-Za-z]*f[A-Za-z]*\b|curl\b.*--fail", before_linux)
    assert "| tar" not in before_linux
    assert HTSLIB_1_21_SHA256 in before_linux
    assert "sha256sum -c" in before_linux

    idx_curl = before_linux.index("curl ")
    idx_sha = before_linux.index("sha256sum -c")
    idx_tar = before_linux.index("tar ")
    assert idx_curl < idx_sha < idx_tar


# ---------------------------------------------------------------------------
# Publishing shell scripts (real script execution against temp git repos)
# ---------------------------------------------------------------------------


def test_publishing_scripts_pass_bash_syntax_check():
    for script in (RELEASE_SH, POST_RELEASE_SH, CONDA_PUBLISH_SH, CONDA_BUILD_SH):
        res = subprocess.run(
            ["bash", "-n", str(script)], check=False, capture_output=True, text=True
        )
        assert res.returncode == 0, f"{script.name} failed bash -n:\n{res.stderr}"


def test_post_release_refuses_unknown_flag_and_non_main_branch(tmp_path):
    res = subprocess.run(
        ["bash", str(POST_RELEASE_SH), "--bogus", "0.8.2"],
        cwd=ROOT,
        check=False,
        capture_output=True,
        text=True,
    )
    assert res.returncode != 0
    assert "Unknown option" in res.stderr

    repo = tmp_path / "repo"
    _init_git_repo(repo, branch="feature")
    (repo / "README.md").write_text("hi\n")
    _git(repo, "add", "README.md")
    _git(repo, "commit", "-m", "init")
    res = subprocess.run(
        ["bash", str(POST_RELEASE_SH), "0.8.2"],
        cwd=repo,
        check=False,
        capture_output=True,
        text=True,
    )
    assert res.returncode != 0
    assert "main" in res.stderr


def _setup_conda_publish_repo(
    tmp_path: pathlib.Path,
    name: str,
    *,
    version: str = "0.8.2",
    sha256: str = "a" * 64,
    preexisting: list[str] = (),
    build_outputs: list[str] = (),
) -> tuple[pathlib.Path, pathlib.Path, pathlib.Path, dict[str, str]]:
    repo = tmp_path / name
    _init_git_repo(repo)
    (repo / "conda").mkdir()
    (repo / "conda" / "meta.yaml").write_text(
        f'{{% set name = "rigel" %}}\n'
        f'{{% set version = "{version}" %}}\n'
        f"source:\n"
        f"  sha256: {sha256}\n"
    )
    _git(repo, "add", "conda/meta.yaml")
    _git(repo, "commit", "-m", "init")

    out_dir = repo / "conda-build-artifacts"
    for rel in preexisting:
        p = out_dir / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(b"stale")

    stub_bin = tmp_path / f"{name}_bin"
    stub_bin.mkdir()
    upload_log = tmp_path / f"{name}_uploads.log"
    prebuild_log = tmp_path / f"{name}_prebuild.log"

    _write_executable(
        stub_bin / "anaconda",
        f"""#!/usr/bin/env bash
set -euo pipefail
case "${{1:-}}" in
    whoami)
        echo "Username: testuser"
        ;;
    upload)
        printf '%s\\n' "$*" >> "{upload_log}"
        cp "${{@: -1}}" "{upload_log}.payload"
        ;;
    *)
        exit 1
        ;;
esac
""",
    )

    _write_executable(
        stub_bin / "conda-build",
        f"""#!/usr/bin/env bash
set -euo pipefail
out=""
while [[ $# -gt 0 ]]; do
    if [[ "$1" == "--output-folder" ]]; then
        out="$2"
        shift 2
    else
        shift
    fi
done
find "$out" -type f | sort > "{prebuild_log}"
if [[ -n "${{STUB_BUILD_OUTPUTS:-}}" ]]; then
    IFS=':' read -r -a files <<< "$STUB_BUILD_OUTPUTS"
    for rel in "${{files[@]}}"; do
        mkdir -p "$out/$(dirname "$rel")"
        printf 'built' > "$out/$rel"
    done
fi
""",
    )

    env = os.environ.copy()
    env["PATH"] = f"{stub_bin}:{env.get('PATH', '')}"
    env["CONDA_BLD_PATH"] = str(tmp_path / "scratch")
    env["STUB_BUILD_OUTPUTS"] = ":".join(build_outputs)
    return repo, upload_log, prebuild_log, env


@_checkout_only
def test_publish_exercises_stable_abi_on_both_python_versions():
    steps = yaml.safe_load(PUBLISH_WORKFLOW.read_text())["jobs"]["wheels"]["steps"]
    env = next(s["env"] for s in steps if s.get("name") == "Build wheels")
    assert {"cp312-*", "cp313-*"}.issubset(env["CIBW_BUILD"].split())
    assert "conserved_cut_shares(" in env["CIBW_TEST_COMMAND"]
    assert "rigel --version" in env["CIBW_TEST_COMMAND"]


@pytest.mark.parametrize("other", [None, "staged", "tracked", "untracked", "bad_digest"])
def test_post_release_accepts_only_untracked_local_notes(tmp_path, other):
    repo, _, _, env = _setup_conda_publish_repo(tmp_path, "post")
    notes = repo / "docs" / "dev"
    notes.mkdir(parents=True)
    (notes / "notes.md").write_text("private\n")
    if other == "staged":
        _git(repo, "add", str(notes / "notes.md"))
    elif other == "tracked":
        (repo / "conda/meta.yaml").write_text("changed\n")
    elif other == "untracked":
        (repo / "other.txt").touch()
    digest = "bad" if other == "bad_digest" else "a" * 64
    reply = {"urls": [{"packagetype": "sdist", "digests": {"sha256": digest}}]}
    _write_executable(tmp_path / "post_bin/curl", f"#!/bin/bash\necho '{json.dumps(reply)}'\n")
    before = (repo / "conda/meta.yaml").read_bytes()
    res = subprocess.run(
        ["bash", str(POST_RELEASE_SH), "0.8.2", "--skip-conda-publish"],
        cwd=repo,
        env=env,
        stdin=subprocess.DEVNULL,
        check=False,
        capture_output=True,
        text=True,
    )
    if other is None:
        assert res.returncode == 0, res.stderr
        assert "nothing to commit" in res.stdout
    else:
        assert res.returncode != 0
        assert ("Invalid sdist" if other == "bad_digest" else "dirty") in res.stderr
    assert (repo / "conda/meta.yaml").read_bytes() == before


def test_real_conda_publish_rejects_placeholder_sha256(tmp_path):
    repo, upload_log, prebuild_log, env = _setup_conda_publish_repo(
        tmp_path,
        "placeholder",
        sha256="UPDATE_WITH_ACTUAL_HASH",
        build_outputs=["linux-64/rigel-0.8.2-py312_0.conda"],
    )
    res = subprocess.run(
        ["bash", str(CONDA_PUBLISH_SH)],
        cwd=repo,
        env=env,
        check=False,
        capture_output=True,
        text=True,
    )
    assert res.returncode != 0
    assert "placeholder sha256" in res.stderr
    assert not prebuild_log.exists()
    assert not upload_log.exists()


def test_real_conda_publish_isolates_build_and_uploads_exact_version(tmp_path):
    repo, upload_log, prebuild_log, env = _setup_conda_publish_repo(
        tmp_path,
        "clean_and_upload",
        version="0.8.2",
        preexisting=[
            "linux-64/rigel-0.8.1-old_0.conda",
            "linux-64/rigel-0.8.2-stale_0.conda",
            "linux-64/rigel-0.8.20-other_0.conda",
        ],
        build_outputs=["linux-64/rigel-0.8.2-fresh_0.conda"],
    )
    res = subprocess.run(
        ["bash", str(CONDA_PUBLISH_SH)],
        cwd=repo,
        env=env,
        check=False,
        capture_output=True,
        text=True,
    )
    assert res.returncode == 0, res.stderr + res.stdout

    assert prebuild_log.read_text() == ""
    for old in ("0.8.1-old", "0.8.2-stale", "0.8.20-other"):
        assert (
            repo / "conda-build-artifacts" / "linux-64" / f"rigel-{old}_0.conda"
        ).read_bytes() == b"stale"

    uploads = upload_log.read_text().splitlines()
    assert len(uploads) == 1
    assert "upload --user testuser " in uploads[0]
    artifact = pathlib.Path(uploads[0].split("testuser ", 1)[1])
    assert artifact.is_relative_to(tmp_path / "scratch")
    assert pathlib.Path(f"{upload_log}.payload").read_bytes() == b"built"
    assert uploads[0].endswith("linux-64/rigel-0.8.2-fresh_0.conda")
    # trap cleans RUN_DIR on exit so scratch does not accumulate build trees.
    assert not list((tmp_path / "scratch").glob("rigel-*"))


def test_real_conda_publish_keeps_the_package_when_the_upload_fails(tmp_path):
    """A failed upload is retried by hand, so it must not throw the finished build away."""
    repo, _, _, env = _setup_conda_publish_repo(
        tmp_path,
        "upload_fails",
        version="0.8.2",
        build_outputs=["linux-64/rigel-0.8.2-fresh_0.conda"],
    )
    stub = pathlib.Path(env["PATH"].split(":", 1)[0]) / "anaconda"
    _write_executable(
        stub, '#!/usr/bin/env bash\n[[ "${1:-}" == whoami ]] && echo "Username: testuser"\n'
    )
    res = subprocess.run(
        ["bash", str(CONDA_PUBLISH_SH)],
        cwd=repo,
        env=env,
        check=False,
        capture_output=True,
        text=True,
    )
    assert res.returncode != 0
    (kept,) = (tmp_path / "scratch").rglob("rigel-0.8.2-fresh_0.conda")
    assert kept.read_bytes() == b"built"
    assert str(kept) in res.stderr + res.stdout


def test_real_conda_publish_fails_when_zero_matching_artifacts(tmp_path):
    repo, upload_log, _prebuild_log, env = _setup_conda_publish_repo(
        tmp_path,
        "zero_artifacts",
        version="0.8.2",
        preexisting=[
            "linux-64/rigel-0.8.1-old_0.conda",
            "linux-64/rigel-0.8.20-other_0.conda",
        ],
        build_outputs=[],
    )
    res = subprocess.run(
        ["bash", str(CONDA_PUBLISH_SH)],
        cwd=repo,
        env=env,
        check=False,
        capture_output=True,
        text=True,
    )
    assert res.returncode != 0
    assert "not found" in res.stderr
    assert not upload_log.exists()
    assert not list((tmp_path / "scratch").glob("rigel-*"))


def test_the_sdist_ships_the_scripts_its_own_tests_import():
    """The tests import the instruments under ``scripts/``, so a source distribution that carries ``tests/`` without
    them cannot collect its own suite."""
    pyproject = tomllib.loads(PYPROJECT.read_text())
    excluded = pyproject["tool"]["scikit-build"]["sdist"]["exclude"]
    assert not [path for path in excluded if path.split("/")[0] in ("scripts", "tests")]


def test_real_conda_publish_fails_when_multiple_matching_artifacts(tmp_path):
    repo, upload_log, _prebuild_log, env = _setup_conda_publish_repo(
        tmp_path,
        "multi_artifacts",
        version="0.8.2",
        build_outputs=[
            "linux-64/rigel-0.8.2-py312h111_0.conda",
            "linux-64/rigel-0.8.2-py312h222_0.conda",
        ],
    )
    res = subprocess.run(
        ["bash", str(CONDA_PUBLISH_SH)],
        cwd=repo,
        env=env,
        check=False,
        capture_output=True,
        text=True,
    )
    assert res.returncode != 0
    assert "Expected exactly 1" in res.stderr
    assert not upload_log.exists()


def _setup_release_repo(
    tmp_path: pathlib.Path,
    name: str,
    *,
    pyproject_version: str,
    meta_version: str,
    sha256_line: str,
    changelog_heading: str = "## [Unreleased]",
) -> tuple[pathlib.Path, dict[str, str]]:
    origin = tmp_path / f"{name}_origin.git"
    _git(tmp_path, "init", "--bare", str(origin))

    repo = tmp_path / name
    _init_git_repo(repo)
    _git(repo, "remote", "add", "origin", str(origin))

    (repo / "pyproject.toml").write_text(f'[project]\nversion = "{pyproject_version}"\n')
    (repo / "CHANGELOG.md").write_text(f"# Changelog\n\n{changelog_heading}\n\n- change\n")
    (repo / "conda").mkdir()
    (repo / "conda" / "meta.yaml").write_text(
        f'{{% set name = "rigel" %}}\n'
        f'{{% set version = "{meta_version}" %}}\n'
        f"source:\n"
        f"  url: https://example.com/rigel_rnaseq-{{{{ version }}}}.tar.gz\n"
        f"{sha256_line}\n"
    )
    _git(repo, "add", "pyproject.toml", "CHANGELOG.md", "conda/meta.yaml")
    _git(repo, "commit", "-m", "init")
    _git(repo, "tag", "v0.8.2")

    stub_bin = tmp_path / f"{name}_bin"
    stub_bin.mkdir()
    _write_executable(
        stub_bin / "curl",
        "#!/usr/bin/env bash\nprintf '404'\n",
    )

    env = os.environ.copy()
    env["PATH"] = f"{stub_bin}:{env.get('PATH', '')}"
    return repo, env


def test_real_release_script_resets_hex_sha256(tmp_path):
    repo, env = _setup_release_repo(
        tmp_path,
        "release_hex",
        pyproject_version="0.8.2",
        meta_version="0.8.2",
        sha256_line="  sha256: bd7ab9d7cdbf6f1f168df1ec12b39120d2578c21b5eb2c55ccc0fb100d66a559",
    )
    res = subprocess.run(
        ["bash", str(RELEASE_SH), "0.9.0"],
        cwd=repo,
        env=env,
        input="n\n",
        check=False,
        capture_output=True,
        text=True,
    )
    assert res.returncode == 0, res.stderr + res.stdout
    meta = (repo / "conda" / "meta.yaml").read_text()
    assert '{% set version = "0.9.0" %}' in meta
    assert "\n  sha256: UPDATE_WITH_ACTUAL_HASH\n" in meta
    assert "bd7ab9d7" not in meta


def test_real_release_script_resets_commented_sha256(tmp_path):
    repo, env = _setup_release_repo(
        tmp_path,
        "release_commented",
        pyproject_version="0.8.2",
        meta_version="0.8.2",
        sha256_line="  # sha256: bd7ab9d7cdbf6f1f168df1ec12b39120d2578c21b5eb2c55ccc0fb100d66a559",
    )
    res = subprocess.run(
        ["bash", str(RELEASE_SH), "0.9.0"],
        cwd=repo,
        env=env,
        input="n\n",
        check=False,
        capture_output=True,
        text=True,
    )
    assert res.returncode == 0, res.stderr + res.stdout
    meta = (repo / "conda" / "meta.yaml").read_text()
    assert '{% set version = "0.9.0" %}' in meta
    assert "\n  sha256: UPDATE_WITH_ACTUAL_HASH\n" in meta
    assert "# sha256:" not in meta


def test_real_release_script_is_idempotent_on_placeholder_sha256(tmp_path):
    repo, env = _setup_release_repo(
        tmp_path,
        "release_idempotent",
        pyproject_version="0.9.0",
        meta_version="0.9.0",
        sha256_line="  sha256: UPDATE_WITH_ACTUAL_HASH",
        changelog_heading="## [0.9.0] - 2026-12-01",
    )
    before = (repo / "conda" / "meta.yaml").read_text()
    res = subprocess.run(
        ["bash", str(RELEASE_SH), "0.9.0", "--force"],
        cwd=repo,
        env=env,
        input="n\n",
        check=False,
        capture_output=True,
        text=True,
    )
    assert res.returncode == 0, res.stderr + res.stdout
    assert (repo / "conda" / "meta.yaml").read_text() == before
    assert "Reset conda/meta.yaml sha256" not in res.stdout


def test_package_arriving_from_another_build_is_never_uploaded(tmp_path):
    repo, uploads, _, env = _setup_conda_publish_repo(tmp_path, "overlap")
    stub = tmp_path / "overlap_bin" / "conda-build"
    stub.write_text(
        "#!/usr/bin/env bash\nset -eu\n"
        "mkdir -p conda-build-artifacts/linux-64\n"
        "touch conda-build-artifacts/linux-64/rigel-0.8.2-foreign_0.conda\n"
    )
    res = subprocess.run(
        ["bash", str(CONDA_PUBLISH_SH)], cwd=repo, env=env, check=False, capture_output=True
    )
    assert res.returncode != 0
    assert not uploads.exists()


def _configure(build, *args, env=None, multi=False):
    if not shutil.which("cmake") or not shutil.which("ninja"):
        pytest.skip("native build checks need CMake and Ninja")
    pytest.importorskip("nanobind")
    return subprocess.run(
        [
            "cmake",
            "-S",
            str(ROOT),
            "-B",
            str(build),
            "-G",
            "Ninja Multi-Config" if multi else "Ninja",
            "-DSKBUILD=ON",
            f"-DPython_EXECUTABLE={sys.executable}",
            *args,
        ],
        text=True,
        capture_output=True,
        check=False,
        env=env,
    )


def test_multiconfig_commands_respect_debug_and_no_module_fuses(tmp_path):
    """No file of any module, in any configuration, may be compiled with products fused into sums: one copy of a formula
    would then round where another does not. `tests/test_em_lanes.py` holds the E-step's results to the same rule."""
    build = tmp_path / "build"
    result = _configure(build, "-DCMAKE_EXPORT_COMPILE_COMMANDS=ON", multi=True)
    assert result.returncode == 0, result.stdout + result.stderr
    rows = json.loads((build / "compile_commands.json").read_text())
    sources = {str(p) for p in (ROOT / "src/rigel").rglob("*.c*") if p.suffix in {".c", ".cpp"}}
    assert sources <= {row["file"] for row in rows}
    for row in rows:
        if row["file"] in sources:
            contract = [f for f in shlex.split(row["command"]) if f.startswith("-ffp-contract")]
            assert contract[-1:] == ["-ffp-contract=off"], row["command"]
    commands = [row["command"] for row in rows if row["file"].endswith("/native/scoring.cpp")]
    debug = shlex.split(next(command for command in commands if "/Debug/" in command))
    release = shlex.split(next(command for command in commands if "/Release/" in command))
    targeted = {"-fno-math-errno", "-fno-trapping-math"}
    assert targeted <= set(release)
    assert not (targeted | {"-DNDEBUG", "-O3"}) & set(debug)
    assert not any(flag.startswith("-flto") for flag in debug)


def test_the_native_code_takes_no_cosine():
    """A compiler may take the sine and the cosine of one angle from a single library call, which rounds otherwise than
    two do, and the numbers then depend on the compiler. The native code takes sines alone and has a cosine by algebra."""
    sources = [p for p in (ROOT / "src/rigel/native").rglob("*") if p.suffix in (".h", ".cpp")]
    assert len(sources) > 20
    assert [p.name for p in sources if re.search(r"\b(sin)?cosf?\s*\(", p.read_text())] == []


def test_static_htslib_reported_by_pkg_config_is_refused(tmp_path):
    archive = tmp_path / "libhts.a"
    archive.touch()
    module = tmp_path / "FindPkgConfig.cmake"
    module.write_text(
        "set(PkgConfig_FOUND TRUE)\n"
        "macro(pkg_check_modules prefix)\n"
        "  set(${prefix}_FOUND TRUE)\n"
        f'  set(${{prefix}}_LINK_LIBRARIES "{archive}")\n'
        "  set(${prefix}_LIBRARIES hts)\n"
        "endmacro()\n"
    )
    env = {key: value for key, value in os.environ.items() if key not in {"PREFIX", "CONDA_PREFIX"}}
    result = _configure(tmp_path / "build", f"-DCMAKE_MODULE_PATH={tmp_path}", env=env)
    assert result.returncode != 0
    assert "static" in result.stderr and "libhts.a" in result.stderr
