import argparse
import statistics
import sys


def read_fai(path):
    """Read sequence IDs and lengths from a FAI file."""
    records = []

    with open(path, "r", encoding="utf-8") as file:
        for line_number, line in enumerate(file, start=1):
            fields = line.rstrip("\n").split("\t")

            if len(fields) < 2:
                raise ValueError(
                    f"{path}:{line_number}: invalid FAI record"
                )

            sequence_id = fields[0]

            try:
                length = int(fields[1])
            except ValueError:
                raise ValueError(
                    f"{path}:{line_number}: sequence length is not "
                    f"an integer: {fields[1]!r}"
                )

            if length < 0:
                raise ValueError(
                    f"{path}:{line_number}: sequence length cannot "
                    f"be negative"
                )

            records.append({
                "id": sequence_id,
                "length": length,
            })

    return records


def build_length_groups(lengths, max_adjacent_gap):
    """
    Group all sequences using adjacent length differences.

    After sorting by length, adjacent sequences belong to the same
    group when their length difference does not exceed
    max_adjacent_gap.

    Group membership is transitive. For example, 100000, 109000,
    and 118000 form one group when max_adjacent_gap is 10000.
    """
    if not lengths:
        return []

    sorted_indices = sorted(
        range(len(lengths)),
        key=lambda index: lengths[index],
    )

    groups = [[sorted_indices[0]]]

    for index in sorted_indices[1:]:
        previous_index = groups[-1][-1]

        adjacent_gap = (
            lengths[index] - lengths[previous_index]
        )

        if adjacent_gap <= max_adjacent_gap:
            groups[-1].append(index)
        else:
            groups.append([index])

    return groups


def find_upper_candidates(lengths, z_threshold):
    """Identify unusually long candidate sequences."""
    if not lengths:
        return set(), [], 0, 0

    median = statistics.median(lengths)
    mad = statistics.median(
        abs(length - median) for length in lengths
    )

    if mad > 0:
        robust_zscores = [
            0.6745 * (length - median) / mad
            for length in lengths
        ]

        candidates = {
            index
            for index, score in enumerate(robust_zscores)
            if score > z_threshold
        }

    else:
        # When MAD is zero, all lengths above the median are
        # treated as upper-tail candidates.
        robust_zscores = [
            0.0 if length == median else None
            for length in lengths
        ]

        candidates = {
            index
            for index, length in enumerate(lengths)
            if length > median
        }

    return candidates, robust_zscores, median, mad


def find_removed_records(
    records,
    z_threshold=3.5,
    max_adjacent_gap=10000,
    max_remove=10,
):
    """
    Remove candidate-only groups from the upper length tail.

    Groups are examined from the largest lengths downward. A whole
    group is removed only when every member is a candidate and the
    cumulative number of removed records does not exceed max_remove.

    Groups are never partially removed.
    """
    lengths = [record["length"] for record in records]

    if not lengths:
        return [], [], set(), 0, 0

    (
        candidate_indices,
        robust_zscores,
        median,
        mad,
    ) = find_upper_candidates(
        lengths,
        z_threshold,
    )

    groups = build_length_groups(
        lengths,
        max_adjacent_gap,
    )

    removed_indices = []
    decisions = []

    # Groups are stored from shortest to longest, so inspect them
    # in reverse order.
    for group in reversed(groups):
        group_candidates = [
            index
            for index in group
            if index in candidate_indices
        ]

        group_lengths = [
            lengths[index] for index in group
        ]

        if not group_candidates:
            decisions.append({
                "group": group,
                "status": "stopped: no candidates",
            })
            break

        if len(group_candidates) != len(group):
            decisions.append({
                "group": group,
                "status": "stopped: contains non-candidates",
            })
            break

        if len(removed_indices) + len(group) > max_remove:
            decisions.append({
                "group": group,
                "status": "stopped: removal limit exceeded",
            })
            break

        removed_indices.extend(group)

        decisions.append({
            "group": group,
            "status": "removed",
        })

    # Write removed IDs in their original FAI order.
    removed_indices.sort()

    return (
        removed_indices,
        decisions,
        candidate_indices,
        median,
        mad,
    )


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Remove candidate-only groups from the upper length "
            "tail of a FAI file and write removed sequence IDs "
            "to standard output."
        )
    )
    parser.add_argument(
        "fai",
        help="Input .fa.fai file",
    )
    parser.add_argument(
        "--z-threshold",
        type=float,
        default=3.5,
        help="Robust Z-score threshold (default: 3.5)",
    )
    parser.add_argument(
        "--length-gap",
        type=int,
        default=10000,
        help=(
            "Maximum length difference between adjacent sequences "
            "in the same group, in base pairs (default: 10000)"
        ),
    )
    parser.add_argument(
        "--max-remove",
        type=int,
        default=10,
        help=(
            "Maximum cumulative number of sequences that may be "
            "removed (default: 10)"
        ),
    )
    parser.add_argument(
        "--verbose",
        action="store_true",
        help="Write filtering details to standard error",
    )

    args = parser.parse_args()

    if args.z_threshold <= 0:
        parser.error("--z-threshold must be greater than 0")

    if args.length_gap < 0:
        parser.error("--length-gap cannot be negative")

    if args.max_remove < 0:
        parser.error("--max-remove cannot be negative")

    try:
        records = read_fai(args.fai)

        (
            removed_indices,
            decisions,
            candidate_indices,
            median,
            mad,
        ) = find_removed_records(
            records,
            z_threshold=args.z_threshold,
            max_adjacent_gap=args.length_gap,
            max_remove=args.max_remove,
        )

    except (OSError, ValueError) as error:
        parser.error(str(error))

    # Write only removed sequence IDs to standard output.
    for index in removed_indices:
        print(records[index]["id"])

    if args.verbose:
        print(
            f"Total sequences: {len(records)}; "
            f"median length: {median}; "
            f"MAD: {mad}; "
            f"candidate sequences: {len(candidate_indices)}; "
            f"removed sequences: {len(removed_indices)}; "
            f"maximum allowed removals: {args.max_remove}",
            file=sys.stderr,
        )

        for number, decision in enumerate(decisions, start=1):
            group = decision["group"]
            group_lengths = [
                records[index]["length"]
                for index in group
            ]
            candidate_count = sum(
                index in candidate_indices
                for index in group
            )

            print(
                f"Top group {number}: "
                f"size={len(group)}; "
                f"candidate_count={candidate_count}; "
                f"min_length={min(group_lengths)}; "
                f"max_length={max(group_lengths)}; "
                f"status={decision['status']}",
                file=sys.stderr,
            )


if __name__ == "__main__":
    main()
