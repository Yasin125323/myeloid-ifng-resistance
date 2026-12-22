BEGIN { FS="\t"; OFS="\t" }
FNR==NR {
  s = $1;
  f = $2 + 1;
  cell_sample[f] = s;
  n_cells[s]++;
  if (!(s in seen)) { seen[s]=1; n_s++; sample_names[n_s]=s; }
  next
}
FNR==1 {
  printf "gene";
  for (i=1; i<=n_s; i++) printf "\t%s", sample_names[i];
  printf "\n";
  next
}
FNR==2 { next }
{
  gene = $1;
  for (s in sums) sums[s] = 0;
  for (idx in cell_sample) {
    s = cell_sample[idx];
    sums[s] += $idx + 0;
  }
  printf "%s", gene;
  for (i=1; i<=n_s; i++) {
    s = sample_names[i];
    printf "\t%.4f", sums[s] / n_cells[s];
  }
  printf "\n";
}
