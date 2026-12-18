#models.py- Stable data models shared by the pipeline stages
from __future__ import annotations
from dataclasses import dataclass, field, asdict
from typing import Any


@dataclass
class Primer: #Primer3 design fields and measurements.
    primer_id: str #unique identifier, "MK0001_P01"
    forward: str #nucleotide sequence of forward primer
    reverse: str #nucleotide sequence of reverse primer
    tm_forward: float #predicted melting temp. of forward primer (deg C)
    tm_reverse: float #predicted melting temp. of reverse primer (deg C)
    gc_forward: float #percentage of forward primer that is Guanine (G) or Cytosine (C)
    gc_reverse: float #GC percentage of the reverse primer
    product_size: int #Predicted length of entire PCR product in base pairs.
    probe: str | None = None #optional internal oligonucleotide sequence for probe-based qPCR
    penalty: float | None = None #Penalty assigned by Primer3. 
                                 #Lower penalty = closer to configuration
                                 #Higher penalty = farther from the configuration

@dataclass
class Marker: #Candidate unique genomic region and associated evidence fields.
    marker_id: str #ex: "MK0001"
    genome_name: str #where the sequence was obtained. ex: "GCF_########.2"
    contig: str #sequence record containing marker in referenced assembly ^
    start_pos: int | None #position that marker begins on ref. contig ^
    end_pos: int | None #position that marker ends
    sequence: str #nucleotide sequence of marker region
    length_bp: int #number of nucleotides in marker sequence
    gc_content: float #Guanine/Cytosine content of entire marker, not just primers
    kmer_mappability_score: float | None = None #GenMap mean mappability across the marker (higher = more uniquely mappable)
    k: int | None = None #k-mer length used by GenMap
    e: int | None = None #number of k-mer mismatches permitted 
        #At k=25 e=2, GenMap scores how often length-25 k-mers occur while allowing up to 2 mismatches.
    processing_seconds: float | None = None  
    presence_fraction_targets: float | None = None #fraction of target genomes in which the marker meets your presence criteria
    presence_in_all_targets: bool | None = None #convenience field indicating if it is a common marker found in all evaluated genomes.
    presence_neighbor_count: int | None = None 
    presence_in_neighbors: bool | None = None
    blast_off_target_hits: int | None = None #Primer oligo BLAST off-targets (summed); filled after Primer3
    closest_gene: str | None = None #gene annotation overlapping or nearest to marker
    primers: list[Primer] = field(default_factory=list) #list of primer-pair designs associated with marker
    score: float | None = None #pipeline's overall marker-priority score
    score_components: dict[str, float] = field(default_factory=dict) #breakdown of how individual features contribute to score
    notes: list[str] = field(default_factory=list) #User-made and readable warnings, observations, etc.

    # Turn this marker into ordinary data for saving in reports.
    def to_dict(self) -> dict[str, Any]:
        return asdict(self)
    