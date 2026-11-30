# Given two IGD files, find the intersection of sites and produce two new IGD files that are
# the same as the original ones, but filtered to the sites in the intersection.
import os
import pyigd
import sys

if __name__ == "__main__":
    if len(sys.argv) < 3:
        print(
            "Usage: igd_intersect_sites.py <igd file 1> <igd file 2>"
        )
        exit(1)

    # We used to support translating between coordinate systems (e.g. GRCh38 and CHM13) on
    # the fly, but simplified everything to the same coordinate system instead.
    def mapped1(p):
        return p
    def mapped2(p):
        return p

    base1 = sys.argv[1]
    assert base1.endswith(".igd")
    base1 = base1[:-4]
    base2 = sys.argv[2]
    assert base2.endswith(".igd")
    base2 = base2[:-4]

    with open(base1 + ".igd", "rb") as f1, open(base2 + ".igd", "rb") as f2:
        common_positions1 = set()
        common_positions2 = set()
        igd_file1 = pyigd.IGDReader(f1)
        igd_file2 = pyigd.IGDReader(f2)

        assert igd_file1.ploidy == igd_file2.ploidy
        ploidy = igd_file1.ploidy
        assert igd_file1.is_phased == igd_file2.is_phased == True
        indivs1 = igd_file1.get_individual_ids()
        indivs2 = igd_file2.get_individual_ids()
        assert len(indivs1) == len(indivs2)
        for i in range(len(indivs1)):
            print(f"{indivs1[i]} <--> {indivs2[i]}")
        sys.stdout.flush()

        vidx1 = 0
        vidx2 = 0
        skipped = 0

        while vidx1 < igd_file1.num_variants and vidx2 < igd_file2.num_variants:
            orig_pos1, flags1 = igd_file1.get_position_and_flags(vidx1)
            orig_pos2, flags2 = igd_file2.get_position_and_flags(vidx2)

            pos1 = mapped1(orig_pos1)
            if pos1 is None:
                skipped += 1
                vidx1 += 1
                continue
            pos2 = mapped2(orig_pos2)
            if pos2 is None:
                skipped += 1
                vidx2 += 1
                continue

            if pos1 < pos2:
                vidx1 += 1
            elif pos2 < pos1:
                vidx2 += 1
            else:
                common_positions1.add(orig_pos1)
                common_positions2.add(pos2)
                vidx1 += 1
                vidx2 += 1
        print(f"Common positions: {len(common_positions1)}, {len(common_positions2)}")
        sys.stdout.flush()

        with open(os.path.basename(base1) + ".intersect.txt", "w") as fout:
            fout.write("\n".join(map(str, sorted(common_positions1))))
        with open(os.path.basename(base2) + ".intersect.txt", "w") as fout:
            fout.write("\n".join(map(str, sorted(common_positions2))))

    print(
        f"Skipped {skipped} variants due to coordinate mapping problems",
        file=sys.stderr,
    )
