"""
Test CLI smoke tests - ensure basic commands work.
"""

import subprocess
import sys


def test_module_invocation():
    """Test that python -m cpvis --help works."""
    result = subprocess.run(
        [sys.executable, "-m", "cpvis", "--help"],
        capture_output=True,
        text=True
    )
    assert result.returncode == 0, f"Failed: {result.stderr}"
    assert "cpvis" in result.stdout.lower()
    assert "render" in result.stdout.lower()


def test_direct_command_help():
    """Test that cpvis --help works (after installation)."""
    # This will only work after pip install -e .
    try:
        result = subprocess.run(
            ["cpvis", "--help"],
            capture_output=True,
            text=True,
            timeout=10
        )
        assert result.returncode == 0, f"Failed: {result.stderr}"
        assert "cpvis" in result.stdout.lower()
    except FileNotFoundError:
        # Skip if not installed
        pass


def test_version():
    """Test --version flag."""
    result = subprocess.run(
        [sys.executable, "-m", "cpvis", "render", "--version"],
        capture_output=True,
        text=True
    )
    assert result.returncode == 0
    assert "cpvis" in result.stdout.lower()


def test_cite():
    """Test --cite flag."""
    result = subprocess.run(
        [sys.executable, "-m", "cpvis", "render", "--cite"],
        capture_output=True,
        text=True
    )
    assert result.returncode == 0
    assert "citation" in result.stdout.lower() or "cite" in result.stdout.lower()


def test_render_help():
    """Test cpvis render --help."""
    result = subprocess.run(
        [sys.executable, "-m", "cpvis", "render", "--help"],
        capture_output=True,
        text=True
    )
    assert result.returncode == 0
    assert "render" in result.stdout.lower()
    assert "--outdir" in result.stdout
    assert "--jobs" in result.stdout
    assert "--recursive" in result.stdout


if __name__ == "__main__":
    test_module_invocation()
    test_direct_command_help()
    test_version()
    test_cite()
    test_render_help()
    print("✓ All CLI smoke tests passed")
