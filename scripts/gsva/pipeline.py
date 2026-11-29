"""Validate GSVA, screen every annotated outcome, and build the team handoff."""
import argparse
from pathlib import Path
import subprocess
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--gsva', type=Path, default=Path('data/analysis/camplab-gsva-v3'))
    parser.add_argument('--clinical', type=Path, default=Path('data/full-validation-all/processed'))
    parser.add_argument('--out', type=Path, required=True, help='Fresh output directory')
    parser.add_argument('--training-samples', type=Path)
    parser.add_argument('--scoring-data', type=Path, default=Path('data/full-validation-all'),
                        help='Original expression source root used by GSVA; clinical updates may be separate')
    parser.add_argument('--allow-readme-drift', action='store_true',
                        help='Record scoring README drift while checking all scientific inputs strictly')
    args = parser.parse_args()
    if args.out.exists():
        parser.error('--out must not already exist')
    scripts = Path(__file__).resolve().parent
    validation = [sys.executable, str(scripts / 'validate.py'), '--out', str(args.gsva),
                  '--log', str(args.gsva / 'run.log'), '--data', str(args.scoring_data)]
    if args.allow_readme_drift:
        validation.append('--allow-readme-drift')
    subprocess.run(validation, check=True)
    command = [sys.executable, str(scripts / 'annotated_outcomes.py'), '--gsva', str(args.gsva),
               '--clinical', str(args.clinical), '--out', str(args.out)]
    if args.training_samples:
        command.extend(['--training-samples', str(args.training_samples)])
    subprocess.run(command, check=True)
    subprocess.run([sys.executable, str(scripts / 'handoff.py'), '--out', str(args.out)], check=True)


if __name__ == '__main__':
    main()
