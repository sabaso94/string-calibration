import re

import pandas as pd

from mpn.figures import fig1_kegg, fig2_headline, fig3_supporting, fig4_fix, headline_sentence, load_tables, results_md

BANNED = ("miscalibrated", "wrong")


def test_headline_sentence_form():
    a = headline_sentence(pd.Series({"estimate": 0.80, "lo": 0.70, "hi": 0.91}))
    b = headline_sentence(pd.Series({"estimate": 1.25, "lo": 1.10, "hi": 1.42}))
    assert re.sub(r"\d+\.\d+", "#", a) == re.sub(r"\d+\.\d+", "#", b)
    assert "0.80 times" in a and "(95% interval 0.70–0.91)" in a
    assert a.startswith("At the same STRING score, the odds that a link of a little-studied protein is confirmed ")
    assert "as often" not in a  # an odds ratio is not a ratio of rates
    assert not any(w in (a + b).lower() for w in BANNED)


def test_figures_render_on_sample(sample_run):
    tables = load_tables(sample_run)
    assert len(fig1_kegg(tables).axes) == 2
    assert len(fig2_headline(tables).axes) == 4
    assert len(fig3_supporting(tables).axes) == 2
    assert len(fig4_fix(tables).axes) >= 1


def test_figure_text_avoids_banned_words(sample_run):
    tables = load_tables(sample_run)
    for fig in (fig1_kegg(tables), fig2_headline(tables), fig3_supporting(tables), fig4_fix(tables)):
        texts = [t.get_text() for ax in fig.axes for t in ax.texts + [ax.title, ax.xaxis.label, ax.yaxis.label]]
        texts += [t.get_text() for t in fig.texts]
        assert not any(w in " ".join(texts).lower() for w in BANNED)


def test_results_md_lists_all_analyses(sample_run):
    import yaml
    from pathlib import Path

    tables = load_tables(sample_run)
    md = results_md(tables)
    analyses = yaml.safe_load((Path(__file__).resolve().parents[1] / "config" / "analyses.yaml").read_text())
    for analysis in analyses["analyses"]:
        assert f"`{analysis}`" in md, analysis
    assert not any(w in md.lower() for w in BANNED)


def test_results_md_has_reliability_tables(sample_run):
    """Final review I7: every analysis's reliability curve (per channel for channel tests) is in results.md."""
    tables = load_tables(sample_run)
    md = results_md(tables)
    assert md.count("Reliability curve:") == len(tables["analyses"])
    section = md.split("### `channels_reactome_human`")[1].split("### ")[0]
    assert "| channel | bin |" in section


def test_fig4_states_absolute_check(sample_run):
    """Spec section 10 (figure 4 'with KEGG unchanged'): each panel states the absolute-check error before and after."""
    tables = load_tables(sample_run)
    fig = fig4_fix(tables)
    texts = " ".join(t.get_text() for ax in fig.axes for t in ax.texts)
    fitted = [t for t, v in tables["fix"].items() if len(v["or"])]
    assert texts.count("calibration error") == len(fitted)
