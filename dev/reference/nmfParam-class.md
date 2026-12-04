# NMF parameter classes

Parameter classes for non-negative matrix factorization with
\[reduceData()\]: \`rcppmlNmfParam\` (RcppML), \`alsNmfParam\`
(alternating least squares, also streamed over disk-backed expression by
GiottoDisk) and \`autoNmfParam\` (chosen per data type). All extend the
virtual \`nmfParam\`. Build them with \[nmfParam()\].
