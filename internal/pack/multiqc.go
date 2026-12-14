package pack

import (
	"path"
	"strings"
)

// Frozen MultiQC 1.33 filename rules. Extra extensions run first, then
// default extensions and edge trims, and finally global exact replacements.
var (
	reportCuts       = strings.Fields(`.sortmerna .umi_dedup _val .markdup _primary .namesorted .umi_extract`)
	reportRemovals   = strings.Fields(`_raw _trimmed _filtered`)
	reportExtensions = strings.Fields(`.gz .fastq .fq .bam .cram .sam .sra .vcf .dat _tophat .pbmarkdup.log .log .stderr .out .spp .fa
.fasta .png .jpg .jpeg .html Log.final ReadsPerGene .flagstat _star_aligned _fastqc .hicup .counts
_counts .txt .tsv .csv .aligned Aligned .merge .deduplicated .dedup .clean .sorted .report
.geneBodyCoverage .inner_distance_freq .junctionSaturation_plot.r .pos.DupRate.xls .GC.xls
_slamdunk _bismark .conpair .concordance .contamination .BEST.results _peaks.xls .relatedness .cnt
.aqhist .bhist .bincov .bqhist .covhist .covstats .ehist .gchist .idhist .ihist .indelhist .lhist
.mhist .qahist .qchist .qhist .rpkm .selfSM .extendedFrags _SummaryStatistics .purple.purity
.purple.qc .trim .bowtie2 .mkD .highfreq .lowfreq .consensus .snpEff .snpeff .scaffolds .contigs
.kraken2 .ccurve .hisat2 _duprate .read_distribution .junction_annotation .infer_experiment
.biotype .ivar .mpileup .primer_trim .mapped .vep _vep ccs _NanoStats .cutadapt .qcML .mosdepth
_gopeaks .readCounts .wgs_contig_mean_cov _overall_mean_cov _coverage_metrics .wgs_fine_hist
.wgs_coverage_metrics .wgs_hist .vc_metrics .gvcf_metrics .ploidy_estimation_metrics
.fragment_length_hist .mapping_metrics .gc_metrics .trimmer_metrics .time_metrics .quant_metrics
.quant.metrics .quant.transcript_coverage .scRNA_metrics .scRNA.metrics .scATAC_metrics
.scATAC.metrics .fastqc_metrics .labels .bammetrics.metrics .filter_summary .cluster_report
.error.spl .error.grp .vgstats _mapq_table _strand_table _isize_table _dup_report _cv_table
_covdist_all _covdist_q40 _CpGRetention _CpHRetentionByReadPos _totalBaseConversionRate
_totalReadConversionRate .sylphmpa _qual`)
	reportTrims = strings.Fields(`. : _ - .r _val .idxstats _trimmed .trimmed .csv .yaml .yml .json _mqc short_summary_ _summary
.summary .align .h5 _matrix .stats .hist .phased .tar runs_ .qc`)
)

func reportName(s string) string {
	name := s
	for _, token := range reportCuts {
		name, _, _ = strings.Cut(name, token)
	}
	for _, token := range reportRemovals {
		name = strings.ReplaceAll(name, token, "")
	}
	for _, token := range reportExtensions {
		name, _, _ = strings.Cut(name, token)
	}
	for _, token := range reportTrims {
		name = strings.TrimPrefix(strings.TrimSuffix(name, token), token)
	}
	if name = strings.TrimSpace(name); name == "" {
		return s
	}
	return name
}

// Reserve both the submitted labels and the actual engine namespace. All
// lanes contribute aliases. A replacement applies to the entire run.
func (a *AST) validReportOwners(rows []any) bool {
	tokens, _ := a.tokens(rows)
	type owner struct{ id, mate string }
	claims := map[string]owner{}
	claim := func(name string, o owner) bool {
		if old, ok := claims[name]; ok && old != o {
			return false
		}
		claims[name] = o
		return true
	}
	type alias struct {
		raw, target string
		who         owner
	}
	var aliases []alias
	replacements := map[string]alias{}
	for _, raw := range rows {
		row := a.rowValues(raw)
		id, _ := sampleOwner(row).(string)
		token := tokens[id]
		pe := paired(row) || row["layout"] == "PE"
		for _, name := range []string{id, token} {
			if reportName(name) != name || !claim(name, owner{id, ""}) {
				return false
			}
			if pe {
				for _, mate := range []string{"1", "2"} {
					if !claim(name+"_"+mate, owner{id, mate}) || !claim(name+" Read "+mate, owner{id, mate}) {
						return false
					}
				}
			}
		}
		replace := false
		for _, mate := range []string{"1", "2"} {
			file, _ := row["fastq_"+mate].(string)
			if file == "" {
				continue
			}
			simple, _, _ := strings.Cut(path.Base(file), ".")
			if simple == "" {
				return false
			}
			if mate == "1" {
				replace = simple != token
			}
			o := owner{id, ""}
			target := token
			if pe {
				o.mate = mate
				target += "_" + mate
			}
			al := alias{simple, "", o}
			if replace {
				al.target = target
				if prev, ok := replacements[simple]; ok && prev != al {
					return false
				}
				replacements[simple] = al
			} else if reportName(simple) != simple {
				return false
			}
			aliases = append(aliases, al)
		}
	}
	for _, al := range aliases {
		resolved := reportName(al.raw)
		if r, ok := replacements[resolved]; ok {
			if r.who != al.who {
				return false
			}
			resolved = r.target
		}
		if al.target != "" && (resolved != al.target || !claim(al.raw, al.who)) {
			return false
		}
		if al.target == "" && al.who.mate == "1" && resolved == tokens[al.who.id] {
			continue
		}
		if !claim(resolved, al.who) {
			return false
		}
	}
	return true
}
