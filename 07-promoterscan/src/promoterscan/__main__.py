from .cli import main

if __name__ == "__main__":  # guard needed for worker processes on Windows (spawn)
    raise SystemExit(main())
