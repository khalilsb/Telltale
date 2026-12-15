from aeroflow import figures, report


def test_every_published_figure_is_registered():
    home = figures.ROOT/"docs/figures"
    published = {p.relative_to(home).as_posix() for p in home.rglob("*") if p.is_file()}
    published = {name for name in published if not name.startswith("archive/")}-{report.CONVERGENCE}
    _, entries = figures.load()
    registered = [name for f in entries for name in f.files]
    assert len(registered) == len(set(registered))
    assert set(registered) == published


def test_registry_entries_point_at_real_files():
    topics, entries = figures.load()
    assert len({f.name for f in entries}) == len(entries)
    for f in entries:
        assert f.topic in topics, f.name
        assert (figures.ROOT/"verification"/f.script).is_file(), f.name
        assert all((figures.ROOT/home).is_file() for home in f.tables.values()), f.name


def test_missing_campaign_is_skipped_not_failed(tmp_path):
    _, entries = figures.load()
    entry = next(f for f in entries if f.saved)
    status, note = figures.build(entry, tmp_path, tmp_path, tmp_path)
    assert status == "skipped" and entry.saved[0] in note


def test_table_difference(tmp_path):
    a, b, c = (tmp_path/n for n in "abc")
    a.write_text("x,y\n1,2\n"); b.write_text("x,y\n1,2.2\n"); c.write_text("x,y\n1\n")
    assert figures.table_difference(a, a) == 0
    assert abs(figures.table_difference(a, b)-.2/2.2) < 1e-15
    assert figures.table_difference(a, c) == float("inf")
