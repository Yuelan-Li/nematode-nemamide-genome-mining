/home/soft/maker-3.01.04/maker/bin/maker -CTL

genome="genome=/wormg/4_maker/1_training/4_combine_results/genome_softmasked.fa"
est="est=/wormg/4_maker/1_training/4_combine_results/maker_11.transcripts.fasta"
protein="protein=/wormg/4_maker/1_training/4_combine_results/maker_11.proteins.fasta"
model_org="model_org="
repeat_protein="repeat_protein="
model_gff="model_gff=/wormg/4_maker/1_training/4_combine_results/maker_11.gff"
est2genome="est2genome=1"
protein2genome="protein2genome=1"

sed -i "s|^genome=.*$|${genome}|" maker_opts.ctl
sed -i "s|^est=.*$|${est}|" maker_opts.ctl
sed -i "s|^protein=.*$|${protein}|" maker_opts.ctl
sed -i "s|^model_org=.*$|${model_org}|" maker_opts.ctl
sed -i "s|^repeat_protein=.*$|${repeat_protein}|" maker_opts.ctl
sed -i "s|^model_gff=.*$|${model_gff}|" maker_opts.ctl
sed -i "s|^est2genome=.*$|${est2genome}|" maker_opts.ctl
sed -i "s|^protein2genome=.*$|${protein2genome}|" maker_opts.ctl