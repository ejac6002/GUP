#test_scoring.py - unit tests for weighted marker scoring and ranking

from genomic_uniquity_pipeline.models import Marker
from genomic_uniquity_pipeline.scoring import rank_markers



def test_specific_marker_ranks_first():

    #use the same kind of weights as the example configuration.
    cfg = {
        "length" : {
            "min" : 100,
            "ideal" : 300,
            "max" : 1000
            },
        "gc" : {
            "min" : 30,
            "ideal" : 50,
            "max" : 70
            },
        "weights" : {
            "length" : 1,
            "gc" : 1,
            "mappability" : 2,
            "target_presence" : 3,
            "blast" : 3,
            "neighbor_absence" : 4
            }
        }

    #this marker is present in all targets and has no off-target evidence.
    good=Marker("A", "g", "c", 1,300, "A" * 300, 300, .5, .95, 25, 2, 
                presence_fraction_targets = 1,
                presence_in_neighbors = False,
                blast_off_target_hits = 0)

    #this marker has weaker target presence and unwanted off-target evidence.
    bad=Marker("B", "g", "c", 1,300, "A" * 300, 300, .5, .5, 25, 2, 
               presence_fraction_targets = .8,
               presence_in_neighbors = True,
               blast_off_target_hits = 4)
    
    assert rank_markers([bad, good], cfg)[0].marker_id == "A"


def test_missing_blast_evidence_is_neutral_until_primers_are_checked():
    cfg = {

        "length": {
            "min" : 100,
            "ideal" : 300,
            "max" : 1000
            },

        "gc" : {
            "min" : 30,
            "ideal" : 50,
            "max" : 70
            },

        "weights" : {
            "length" : 1,
            "gc" : 1,
            "mappability" : 2,
            "target_presence" : 3,
            "blast" : 3,
            "neighbor_absence" : 4
            }
            
        }
    
    marker=Marker("A", "g", "c", 1,300, "A" * 300, 300, .5, .95, 25, 2, presence_fraction_targets = 1)

    rank_markers([marker], cfg)

    # Primer-vs-DB BLAST happens after design; missing counts stay neutral (1.0),
    # while unknown neighbor presence still scores as 0.0.
    assert marker.score_components["blast"] == 1.0
    assert marker.score_components["neighbor_absence"] == 0.0


def test_disabled_genmap_is_left_out_of_the_score():
    cfg = {
        "length": {"min": 100, "ideal": 300, "max": 1000},
        "gc": {"min": 30, "ideal": 50, "max": 70},
        "weights": {
            "length": 1, "gc": 1, "mappability": 2,
            "target_presence": 3, "blast": 3, "neighbor_absence": 4,
        },
    }
    marker = Marker(
        "A", "g", "c", 1, 300, "A" * 300, 300, 0.5,
        presence_fraction_targets=1, presence_in_neighbors=False, blast_off_target_hits=0,
        notes=["genmap_disabled"],
    )
    rank_markers([marker], cfg)
    assert "mappability" not in marker.score_components
    weighed = (
        marker.score_components["length"]
        + marker.score_components["gc"]
        + 3 * marker.score_components["target_presence"]
        + 3 * marker.score_components["blast"]
        + 4 * marker.score_components["neighbor_absence"]
    )
    assert marker.score == 100.0 * weighed / 12