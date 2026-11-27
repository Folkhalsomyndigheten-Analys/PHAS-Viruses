process depth_to_bed {
    
    /*
    Runs depth to bed script to filter regions with low coverage
    
    input:
        tuple: sample_name, path to depth file
        val: minimum depth value
    output:
        tuple: sample_name, bed file
    */

    container "python:3.11"

    input:
    tuple val(prefix), path(depth)
    val(min_depth)

    output:
    tuple val(prefix), path("*.bed"), emit: low_cov_regions

    script:
    """
    python3 - ${depth} ${min_depth} > ${prefix}_low_cov.bed << 'PYTHON_SCRIPT'
import sys

def depth_to_bed(depth_file, min_depth):
    with open(depth_file, "r") as f:
        # reads the first line and initialise pos and depth
        first_line = f.readline()
        splitted_first_line = first_line.strip().split("\\t")
        chrom = splitted_first_line[0]  # this script assume only one chrom
        pos = splitted_first_line[1]
        depth = splitted_first_line[2]
        for line in f:
            splitted_line = line.strip().split("\\t")
            new_pos = splitted_line[1]
            new_depth = splitted_line[2]

            while depth == new_depth:
                break
            else:  # different depths
                # bed3 is chrom, start, stop, zero-based, stop non-inclusive
                if int(depth) < min_depth:
                    print(chrom, int(pos) - 1, int(new_pos) - 1, sep="\\t")
                pos = new_pos
                depth = new_depth

        # deal with the last chunk of bases potentially having the same coverage
        if int(depth) < min_depth:
            print(chrom, int(pos) - 1, int(new_pos) - 1, sep="\\t")

# Parse command line arguments
depth_file = sys.argv[1]
min_depth = int(sys.argv[2])

# Run the function
depth_to_bed(depth_file, min_depth)
PYTHON_SCRIPT
    """
}
