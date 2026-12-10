"""Reintroduce one precisely scoped arithmetic defect in a disposable SDK tree."""
import argparse
from pathlib import Path

MUTATIONS = {
    "softmax_unshifted": (
        """            let max = row
                .iter()
                .map(|e| e.to_f32())
                .fold(f32::NEG_INFINITY, f32::max);
            let sum: f32 = row.iter().map(|e| (e.to_f32() - max).exp()).sum();
            row.iter()
                .map(move |e| Value::from_f32((e.to_f32() - max).exp() / sum))""",
        """            let sum: Value = row.iter().map(|&e| e.exp()).sum();
            row.iter().map(move |&e| e.exp() / sum)""",
    ),
    "kan_bf16": (
        """                let mut sum = 0.0f32;
                for in_idx in 0..n_in {
                    for k_idx in 0..n_ks {
                        let flat_idx = ((in_idx * n_ks + k_idx) * n_batch) + batch_idx;
                        sum += chunk_ikb[flat_idx].to_f32();
                    }
                }
                Value::from_f32(sum)""",
        """                let mut sum = Value::from_f32(0.);
                for in_idx in 0..n_in {
                    for k_idx in 0..n_ks {
                        let flat_idx = ((in_idx * n_ks + k_idx) * n_batch) + batch_idx;
                        sum += chunk_ikb[flat_idx];
                    }
                }
                sum""",
    ),
}

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mutation", choices=MUTATIONS)
    parser.add_argument("source", type=Path)
    args = parser.parse_args()
    old, new = MUTATIONS[args.mutation]
    source = args.source.read_text()
    if source.count(old) != 1:
        raise ValueError("Mutation requires exactly one matching source block")
    args.source.write_text(source.replace(old, new))


if __name__ == "__main__":
    main()
