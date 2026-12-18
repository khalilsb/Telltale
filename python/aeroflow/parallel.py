"""How many workers a verification script's pool may use (#61).

A script that runs independent solves in a pool asks `workers(jobs, reserved)`.
`reserved` is the number of processors its CTest test reserves with the PROCESSORS
property in CMakeLists.txt.

- Alone on the machine (`aero verify`, or the script run by hand), a pool may use
  half the logical processors, and never fewer than it reserves.
- When tests run at once (`aero verify --jobs` sets AERO_SHARED), a pool keeps to
  what it reserves, so ctest's count of busy processors stays true.
- AERO_WORKERS, when set, caps every pool: for a machine that is doing other work.

Pools change only when the solves run. Each solve, and each check made from it,
is the same, so no recorded number depends on the worker count.
"""
import os


def workers(jobs, reserved=4):
    """Workers for a pool of `jobs` independent jobs."""
    count = reserved if os.environ.get("AERO_SHARED") else max(reserved, (os.cpu_count() or 2)//2)
    if os.environ.get("AERO_WORKERS"):
        count = min(count, int(os.environ["AERO_WORKERS"]))
    return max(1, min(count, jobs))


def run_all(pool, work, jobs, cost=None):
    """work(job) for every job, in the pool, with the results in the order of jobs.

    With cost, the costliest jobs start first, so a long one does not start last.
    As with pool.map, the first job in order that failed raises.
    """
    jobs = list(jobs)
    order = sorted(range(len(jobs)), key=lambda k: -cost(jobs[k])) if cost else range(len(jobs))
    futures = {k: pool.submit(work, jobs[k]) for k in order}
    return [futures[k].result() for k in range(len(jobs))]
