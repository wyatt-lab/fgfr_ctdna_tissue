using DelimitedFiles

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

function describe_region(chr, genes)
	if isempty(genes)
		return chr
	elseif length(genes) == 1
		return genes[1]
	else
		return join(genes, ", ")
	end
end

function annotate(r::Rearrangement)
	annotation = ""
	# Report the rearrangement type and size
	return @sprintf("%s from %s to %s",
		uppercasefirst(rearrangement_type(r)),
		describe_region(r.chr_1, r.genes_1),
		describe_region(r.chr_2, r.genes_2))
end

function best_spanning_read(reads::AbstractVector)
	min_flank = map(reads) do read
		left, right = split(read, '|')
		min(sum(isuppercase, left) - 5 * sum(islowercase, left),
			sum(isuppercase, right) - 5 * sum(islowercase, right))
	end
	return reads[argmax(min_flank)]
end

out = open("rearrangements_raw.tsv", "w")
println(out, "SAMPLE\tANNOTATION\tCHROM.1\tSTRAND.1\tPOSITION.1\tNEARBY FEATURES.1\tCHROM.2\tSTRAND.2\tPOSITION.2\tNEARBY FEATURES.2\tREPRESENTATIVE READ\tSUPPORTING READS\tSIGNATURE")

for f in readdir("annotated")
	s = split(f, ".")[1]
	d = readdlm("annotated/$f", '\t')
	rearrs = Rearrangement.(eachrow(d[2:end, :]), nearby_distance=10000)
	i = 0
	for r in eachrow(d[2:end , :])
		i = i + 1
		chr1 = r[1]
		strand1 = r[2]
		pos1 = r[3]
		nf1 = r[4]
		chr2 = r[5]
		strand2 = r[6]
		pos2 = r[7]
		nf2 = r[8]
		rr = best_spanning_read(split(r[9], ";"))
		srs = r[9]
		sig = r[10]
		annotation = annotate(rearrs[i])
		println(out, "$s\t$annotation\t$chr1\t$strand1\t$pos1\t$nf1\t$chr2\t$strand2\t$pos2\t$nf2\t$rr\t$srs\t$sig")
	end
end

close(out)
exit()
