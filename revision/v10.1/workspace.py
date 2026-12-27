"""Create a disposable copy in the layout expected by the original research scripts."""
import argparse
import re
import shutil
from pathlib import Path

HERE = Path(__file__).resolve().parent


def materialize(dst, figures_only):
    dst = dst.resolve()
    if dst.exists() or dst.is_relative_to(HERE.parent.parent):
        raise SystemExit("Choose a NEW folder outside the repository, ideally with a short name.")
    dst.mkdir(parents=True)
    project = dst / "figures-project"
    shutil.copytree(HERE / "research/figures-project", project)
    # These historical generators use a machine-specific path. Only edit the new copies.
    for script in (project / "tcom_manuscript_v4/figures").glob("compute*.py"):
        code = script.read_text(encoding="utf-8-sig")
        code, count = re.subn(r"^REPO_DIR = r.*$", "REPO_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), '../..'))",
                              code, flags=re.M)
        if count != 1:
            raise ValueError(f"Check the path definition in {script}")
        script.write_text(code, encoding="utf-8")
    if not figures_only:
        for name in ("output", "WPT_coauthor_draft", "sensitivity-pretests"):
            shutil.copytree(HERE / "research" / name, dst / name)
        shutil.copytree(HERE / "supplement", dst / "sensitivity-pretests/data")
        for name in ("baseline", "revision/physical-regime"):
            shutil.copytree(HERE.parent.parent / name, dst / "WPT-paper" / name,
                            ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
    print(f"Working copy created in {dst}. No analyses have been run.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--figures-only", action="store_true")
    args = parser.parse_args()
    materialize(args.destination, args.figures_only)
