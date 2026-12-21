"""bin/pipe_status.sh: the exit status of a failed pipe, keeping an out-of-memory kill (137, 140) visible behind
a later stage's failure, so the task is retried with more memory (DESIGN.md, Failures)."""

import subprocess
from pathlib import Path

import pytest

BIN = Path(__file__).parents[1] / 'bin'


@pytest.mark.parametrize(
    ('statuses', 'expected'),
    [
        ((137, 1, 0), 137),  # the aligner was killed, and the next tool failed on the truncated stream
        ((0, 1, 137), 137),
        ((141, 140, 1), 140),
        ((1, 2, 0), 2),  # no kill: the rightmost failure, as pipefail gives
        ((141, 0, 3), 3),
        ((0, 0, 0), 0),
    ],
)
def test_an_oom_kill_anywhere_in_the_pipe_is_the_status(statuses, expected):
    result = subprocess.run([BIN / 'pipe_status.sh', *map(str, statuses)], check=False)
    assert result.returncode == expected


def test_a_task_script_exits_137_when_a_killed_stage_is_followed_by_a_failure():
    # as the align scripts use it, under the processes' shell options. Without it, this pipe's status is 1
    script = (
        f'PATH={BIN}:$PATH\n'
        'sh -c \'kill -9 $$\' | (cat > /dev/null; exit 1) | cat || pipe_status.sh "${PIPESTATUS[@]}"\n'
        'echo not reached\n'
    )
    result = subprocess.run(['bash', '-euo', 'pipefail', '-c', script], capture_output=True, text=True, check=False)
    assert result.returncode == 137
    assert 'not reached' not in result.stdout
