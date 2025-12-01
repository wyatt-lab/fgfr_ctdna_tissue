
__precompile__()

module Rearrangements_AM

export Rearrangement, annotate, best_spanning_read, rearrangement_type
export read_rearrangements

using DelimitedFiles, Printf

struct Rearrangement
	chr_1::String
	pos_1::Int
	strand_1::Char
	genes_1::Vector{String}
	chr_2::String
	pos_2::Int
	strand_2::Char
	genes_2::Vector{String}
end

function Rearrangement(cols::AbstractVector; nearby_distance=10_000)
	chr_1 = cols[1]; pos_1 = cols[3]; strand_1 = cols[2][1]
	chr_2 = cols[5]; pos_2 = cols[7]; strand_2 = cols[6][1]
	genes_1 = nearby_genes(cols[4], nearby_distance)
	genes_2 = nearby_genes(cols[8], nearby_distance)
	return Rearrangement(chr_1, pos_1, strand_1, genes_1,
		chr_2, pos_2, strand_2, genes_2)
end

# Allow using Rearrangement as a key in dictionaries
Base.hash(r::Rearrangement) = hash(r.pos_1 + r.pos_2)
Base.:(==)(a::Rearrangement, b::Rearrangement) = (a.pos_1 == b.pos_1 && a.pos_2 == b.pos_2 && a.chr_1 == b.chr_1 && a.chr_2 == b.chr_2 && a.strand_1 == b.strand_1 && a.strand_2 == b.strand_2) 

signature(cols::AbstractVector) = @sprintf("%s:%s:%d <-> %s:%s:%d",
	cols[1], cols[2][1], cols[3], cols[5], cols[6][1], cols[7])
signature(r::Rearrangement) = @sprintf("%s:%s:%d <-> %s:%s:%d",
		r.chr_1, r.strand_1, r.pos_1, r.chr_2, r.strand_2, r.pos_2)

function human_dist(dist)
	if dist < 1000
		return "$(dist) bp"
	elseif dist < 100_000
		return @sprintf("%.1f kb", dist / 1000)
	elseif dist < 1_000_000
		return @sprintf("%d kb", dist / 1000)
	else
		return @sprintf("%.1f Mb", dist / 1_000_000)
	end
end

function nearby_genes(genes_str, max_dist)
	genes = fill("", 0)
	if genes_str == ""; return genes; end
	for part in split(genes_str, ", ")
		m = match(r"(.+) \((\d+)\)", part)
		if m == nothing; continue; end
		gene = m.captures[1]; dist = parse(Int, m.captures[2])
		if dist <= max_dist; push!(genes, gene); end
	end
	return genes
end

function best_spanning_read(reads::AbstractVector)
	min_flank = map(reads) do read
		left, right = split(read, '|')
		min(sum(isuppercase, left) - 5 * sum(islowercase, left),
			sum(isuppercase, right) - 5 * sum(islowercase, right))
	end
	return reads[argmax(min_flank)]
end

# Read all rearrangements in an entire sample cohort into memory. For each
# accepted rearrangement, the code also looks for evidence in other samples
# using the non-filtered original SV files.
function read_rearrangements(dir; nearby_distance=10_000)
	samples = [s[1:end-3] for s in readdir("$dir/annotated") if endswith(s, ".sv")]
	rearrangements = Dict{Rearrangement, Dict{String, Vector{String}}}()
	for sample in samples
		d = readdlm("$dir/annotated/$sample.sv", '\t')
		for r in Rearrangement.(eachrow(d[2:end, :]), nearby_distance=nearby_distance)
			get!(rearrangements, r, Dict())
		end
	end

	# Count supporting read counts based on the non-filtered .sv files
	for sample in samples
		d = readdlm("$dir/original/$sample.sv", '\t')
		for r in 2:size(d, 1)
			rearr = Rearrangement(d[r, :])
			evidence = get(rearrangements, rearr, nothing)
			if evidence == nothing; continue; end
			evidence[sample] = split(d[r, 9], ';')
		end
	end
	return rearrangements
end

function rearrangement_type(r::Rearrangement)
	annotation = ""
	if r.chr_1 == r.chr_2
		if r.strand_1 == r.strand_2
			if (r.strand_1 == '+') == (r.pos_1 < r.pos_2)
				annotation = @sprintf("%s deletion",
					human_dist(abs(r.pos_2 - r.pos_1) - 1))
			else
				annotation = @sprintf("%s tandem duplication",
					human_dist(abs(r.pos_2 - r.pos_1) + 1))
			end
		elseif abs(r.pos_1 - r.pos_2) < 5e3
			annotation = "inversion"
		else
			annotation = "intrachromosomal translocation"
		end
	else
		annotation = "interchromosomal translocation"
	end
	return annotation
end

# AR gene structure
AR_START = 67_544_021; AR_STOP = 67_730_619;
UTR5_START = 67_544_031; UTR3_START = 67_723_842;
EX1_START = 67_545_147; EX1_END = 67_546_762;
EX2_START = 67_643_256; EX2_END = 67_643_407;
EX3_START = 67_686_010; EX3_END = 67_686_126;
EX4_START = 67_711_401; EX4_END = 67_711_689;
EX5_START = 67_717_477; EX5_END = 67_717_622;
EX6_START = 67_721_832; EX6_END = 67_721_963;
EX7_START = 67_722_826; EX7_END = 67_722_984;
EX8_START = 67_723_685; 

function describe_region(chr, genes)
	if isempty(genes)
		return chr
	elseif length(genes) == 1
		return genes[1]
	else
		return join(genes, ", ")
	end
end

function describe_ar_region(pos)
	if pos < AR_START
		return "$(human_dist(AR_START - pos)) upstream of AR"
	elseif pos < EX1_END; return "AR exon 1";
	elseif pos < EX2_START; return "AR intron 1";
	elseif pos < EX2_END; return "AR exon 2";
	elseif pos < EX3_START; return "AR intron 2";
	elseif pos < EX3_END; return "AR exon 3";
	elseif pos < EX4_START; return "AR intron 3";
	elseif pos < EX4_END; return "AR exon 4";
	elseif pos < EX5_START; return "AR intron 4";
	elseif pos < EX5_END; return "AR exon 5";
	elseif pos < EX6_START; return "AR intron 5";
	elseif pos < EX6_END; return "AR exon 6";
	elseif pos < EX7_START; return "AR intron 6";
	elseif pos < EX7_END; return "AR exon 7";
	elseif pos < EX8_START; return "AR intron 7";
	elseif pos < UTR3_START; return "AR exon 8";
	elseif pos < AR_STOP; return "AR 3'-UTR";
	else; return "$(human_dist(pos - AR_STOP)) downstream of AR"; end
end

function annotate(r::Rearrangement)
	annotation = ""

	# Identify ETS rearrangements in prostate cancer
	# TODO: Be more strict about the coordinates and orientations
	if "ERG" in r.genes_1 && "TMPRSS2" in r.genes_2
		annotation = "TMPRSS2-ERG fusion"
	elseif "TMPRSS2" in r.genes_1 && "ETV1" in r.genes_2
		annotation = "TMPRSS2-ETV1 fusion"
	elseif "ETV1" in r.genes_1 && "HNRNPA2B1" in r.genes_2
		annotation = "HNRNPA2B1-ETV1 fusion"
	elseif "FOXA1" in r.genes_1 && "ETV1" in r.genes_2
		annotation = "AL121790.1-ETV1 fusion (aka MIPOL1-ETV1)"
	elseif "RP11-599B13.3" in r.genes_1 && "ETV4" in r.genes_2
		annotation = "ALOX12B-ETV4 fusion"
	elseif "ELK4" in r.genes_1 && "SLC45A3" in r.genes_2 && r.strand_1 == r.strand_2
		annotation = "Deletion between SLC45A3 and ELK4"
	end
	if annotation != ""; return annotation; end

	# AR rearrangement if at least one breakpoint is inside AR
	bp1_inside_ar = (r.chr_1 == "chrX" && AR_START <= r.pos_1 <= AR_STOP)
	bp2_inside_ar = (r.chr_2 == "chrX" && AR_START <= r.pos_2 <= AR_STOP)
	if bp1_inside_ar || bp2_inside_ar
		rtype = rearrangement_type(r)

		if occursin("deletion", rtype)
			start = min(r.pos_1, r.pos_2)
			stop = max(r.pos_1, r.pos_2)
			annotation = "$(uppercasefirst(rtype)) from $(describe_ar_region(start)) to $(describe_ar_region(stop))"
			
			# Determine if intragenic AR deletion is LBD truncating
			if start < EX3_END
				# Not LBD truncating, because disrupts exons 1 - 3
			elseif start > UTR3_START
				# Not LBD truncating, as deletion does not affect CDS
			elseif (EX3_END < start && stop < EX4_START) ||
				(EX4_END < start && stop < EX5_START) ||
				(EX5_END < start && stop < EX6_START) ||
				(EX6_END < start && stop < EX7_START) ||
				(EX7_END < start && stop < EX8_START)
				# Not LBD truncating, as deletion is fully inside an intron
			else
				annotation = "AR LBD truncating $(lowercasefirst(annotation))"
			end

		elseif occursin("tandem duplication", rtype)
			start = min(r.pos_1, r.pos_2)
			stop = max(r.pos_1, r.pos_2)
			annotation = "$(uppercasefirst(rtype)) from $(describe_ar_region(start)) to $(describe_ar_region(stop))"

			# Determine if intragenic AR tandem duplication is LBD truncating
			if stop < EX3_END
				# Not LBD truncating, needs to duplicate exons 1 - 3 at least
			elseif start > UTR3_START
				# Not LBD truncating, since does not affect CDS
			elseif AR_START < start < EX3_END
				# Not LBD truncating, since disrupts exons 1 - 3
			elseif (EX3_END < start && stop < EX4_START) ||
				(EX4_END < start && stop < EX5_START) ||
				(EX5_END < start && stop < EX6_START) ||
				(EX6_END < start && stop < EX7_START) ||
				(EX7_END < start && stop < EX8_START)
				# Not LBD truncating, since fully inside an intron
			elseif start < AR_START && EX3_END < stop < EX8_START
				annotation = "AR LBD truncating $(lowercasefirst(annotation))"
			elseif EX3_END < start && stop < EX8_START
				annotation = "AR LBD truncating $(lowercasefirst(annotation))"
			end

		elseif (EX3_END < r.pos_1 < UTR3_START && r.strand_1 == '+') &&
			!(r.chr_2 == "chrX" && AR_START < r.pos_2 < EX3_END)
			# Truncating inversion or interchromosomal translocation
			other_region = r.chr_2 == "chrX" ? describe_ar_region(r.pos_2) :
				r.chr_2
			annotation = "$(uppercasefirst(rtype)) from $(describe_ar_region(r.pos_1)) to $(other_region)"
			annotation = "AR LBD truncating $(lowercasefirst(annotation))"

		elseif (EX3_END < r.pos_2 < UTR3_START && r.strand_2 == '-') &&
			!(r.chr_1 == "chrX" && AR_START < r.pos_1 < EX3_END)
			# Truncating inversion or interchromosomal translocation
			other_region = r.chr_1 == "chrX" ? describe_ar_region(r.pos_1) :
				r.chr_1
			annotation = "$(uppercasefirst(rtype)) from $(describe_ar_region(r.pos_2)) to $(other_region)"
			annotation = "AR LBD truncating $(lowercasefirst(annotation))"

		else
			# Inversion or interchromosomal translocation where neither
			# breakpoint is inside the LBD critical region
			reg_1 = r.chr_1 == "chrX" ? describe_ar_region(r.pos_1) : r.chr_1
			reg_2 = r.chr_2 == "chrX" ? describe_ar_region(r.pos_2) : r.chr_2
			if bp1_inside_ar
				annotation = "$(uppercasefirst(rtype)) from $reg_1 to $reg_2"
			else
				annotation = "$(uppercasefirst(rtype)) from $reg_2 to $reg_1"
			end
		end

	elseif (r.chr_1 == "chrX" && 66_890_000 < r.pos_1 < 66_920_000) || (r.chr_2 == "chrX" && 66_890_000 < r.pos_2 < 66_920_000)
		annotation = "AR enhancer rearrangement"

	elseif (r.chr_1 == "chrX" && 66_890_000 < r.pos_1 < 67_750_000) || (r.chr_2 == "chrX" && 66_890_000 < r.pos_1 < 67_750_000)
		annotation = "AR neighborhood rearrangement"
	end
	if annotation != ""; return annotation; end

	# Just report the rearrangement type and size
	return @sprintf("%s from %s to %s",
		uppercasefirst(rearrangement_type(r)),
		describe_region(r.chr_1, r.genes_1),
		describe_region(r.chr_2, r.genes_2))
end

end
