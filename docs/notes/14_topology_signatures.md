# Exact rooted topology signatures

A posterior tree draw is represented by the set of descendant-tip sets of its internal nodes. For two draws with identical taxa, equality of these rooted clades is invariant to child order and branch lengths, but not to a different topology.

The parser visits Newick tokens once and maintains a stack of open internal nodes. Finishing a child unions its descendant labels into its parent. Finishing an internal node records that clade and consumes the optional internal support/name and length without adding a taxon. Comments and single-quoted labels with doubled-quote escapes are handled explicitly. Duplicate or empty tip labels, malformed lengths and trailing text fail before counting a draw. The serializer quotes names containing whitespace or Newick delimiters to preserve their literal identities. It retains the project's original plain identifiers unchanged.

Input scanning is O(L) for text length L; copying and hashing descendant sets costs the total size of the emitted clade memberships, O(n²) in a comb tree and O(n log n) in a balanced binary tree. The explicit stack avoids recursive parser depth. This correction makes the topology observations well defined on the supported input syntax. It does not improve posterior mixing, validate a historical estimate or establish convergence of the earlier observed campaign.
