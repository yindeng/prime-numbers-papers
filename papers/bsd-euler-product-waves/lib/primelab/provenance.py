"""Record which version of the repository (and so of this library) produced a result."""
import os, subprocess

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

def provenance():
    """{'commit': sha or None, 'dirty': True if lib/ has uncommitted changes}. Put it in every output file."""
    def git(*args):
        try: return subprocess.run(['git', '-C', _ROOT, *args], capture_output=True, text=True, check=True).stdout.strip()
        except (OSError, subprocess.CalledProcessError): return None
    commit = git('rev-parse', 'HEAD')
    status = git('status', '--porcelain', '--', 'lib')
    return {'commit': commit, 'dirty': bool(status) if status is not None else None}

def provenance_line():
    """One-line form for text outputs and logs."""
    p = provenance()
    return f"# primelab commit {p['commit']}{' (lib/ modified)' if p['dirty'] else ''}"
