# ION RUSH: beta test

ION RUSH is the cyclotron trainer of this repository
(`docs/training/SPEC.md`). It is a desktop application (Python, Qt).
It runs on macOS, Linux and Windows; it has been tested on macOS only.

The game uses closed-form models (tier T0). They are not validated
against LIONS tracking: scores and machine behaviour are for training
and for testing the game, not for physics claims.

## 1. Install uv

uv installs Python and every package the game needs.

macOS and Linux:

```bash
curl -LsSf https://astral.sh/uv/install.sh | sh
```

Windows (PowerShell):

```powershell
powershell -ExecutionPolicy ByPass -c "irm https://astral.sh/uv/install.ps1 | iex"
```

Open a new terminal afterwards, then check with `uv --version`.

## 2. Get the code

```bash
git clone https://github.com/aghribi/LIONS-simulation.git
cd LIONS-simulation
```

No account is needed: the repository is public.

## 3. Install and run

```bash
uv sync --extra game
uv run --extra game lions-arcade
```

The first `uv sync` downloads Python 3.10 or later if none is found,
and the packages (about 0.6 GB on macOS). Later starts take a few
seconds.

To get the latest version:

```bash
git pull
uv sync --extra game
```

### Optional: all tuning methods

Some tuning methods (key O) need extra packages, PyTorch among them
(a large download):

| Methods | Install |
|---|---|
| Coach, Nelder-Mead, Bayesian opt., NSGA-II, CMA-ES, Random | included in `--extra game` |
| PPO (RL) | `--extra rl` |
| TuRBO, constrained BO, MOBO | `--extra bo` |

```bash
uv sync --extra game --extra rl --extra bo
uv run --extra game --extra rl --extra bo lions-arcade
```

A method whose packages are missing does not start. The first PPO run
on a challenge trains a policy (seed 0), which takes a while.

## 4. Controls

| Key | Action |
|---|---|
| Enter, A, Space | next screen, start |
| Up, Down | choose a line or a knob |
| Left, Right | turn the knob (Shift: fine) |
| Hold Space | beam on (missions) |
| T | tutorial: a helper says what to do, no clock, no score |
| O | let a tuning method try the challenge |
| B | what runs behind: what the game computes and what it does not |
| Esc | back |

Each level shows its own controls on screen.

## 5. What is stored

Everything stays on your computer, in `~/.lions_arcade` (on Windows,
`C:\Users\<you>\.lions_arcade`):

- the high-score table, with the initials you type;
- run logs (knobs, readings, scores, a random id; no name, no
  initials), only if you answer Y to "HELP THE RESEARCH?" at the start
  of a game;
- trained PPO policies, under `policies/`.

Nothing is sent anywhere. To share your run logs, send the files of
that folder.

## 6. Feedback

Open an issue at https://github.com/aghribi/LIONS-simulation/issues
(a GitHub account is needed). Give the level or mission, what
you did, what happened and what you expected, your system, and the
output of `git describe --always --dirty`.

## 7. Known problems

- Linux, `Could not load the Qt platform plugin "xcb"`: install the
  XCB libraries of your distribution (on Debian or Ubuntu,
  for example `sudo apt install libxcb-xinerama0 libxkbcommon-x11-0`).
  Not tested yet.

## 8. Uninstall

Delete the `LIONS-simulation` folder and `~/.lions_arcade`.
