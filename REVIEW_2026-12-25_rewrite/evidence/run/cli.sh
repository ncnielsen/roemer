R="nice -n 10 <TARGET>/release/roemer"; A=<SCRATCH>/areas/run; D=$A/out/cli; rm -rf $D; mkdir -p $D; cd $D
sed 's/t_end = 4.0/t_end = 0.5/' $A/files/p_kill.toml > a.toml; cp a.toml b.toml; sed 's/rho_c = 1.28e-3/rho_c = 1.28e-3\nk = inf/' $A/files/p_star.toml > bad.toml; cp $A/files/p_ghl.toml g.toml
echo "-- first run"; $R run --out o a.toml 2>&1 | tail -2; echo "status ${PIPESTATUS[0]}"
echo "-- again"; $R run --out o a.toml 2>&1 | tail -2
echo "-- comment added"; echo "# c" >> a.toml; $R run --out o a.toml 2>&1 | tail -2
echo "-- another t_end"; sed -i 's/t_end = 0.5/t_end = 0.75/' a.toml; $R run --out o a.toml 2>&1 | grep -v "time per" | head -3
echo "-- a panic in the first of two files"; $R run --out p bad.toml b.toml 2>&1 | tail -4; echo "status ${PIPESTATUS[0]}; outputs: $(ls p)"
echo "-- GH twice"; $R run --out o g.toml 2>&1 | tail -1; $R run --out o g.toml 2>&1 | tail -2
echo "-- check of files that would panic or fail"; $R check bad.toml 2>&1 | tail -3; echo "status ${PIPESTATUS[0]}"
sed 's/spacing = 0.5/spacing = nan/' b.toml > n.toml; $R check n.toml 2>&1 | tail -3; echo "status ${PIPESTATUS[0]}"
echo "-- a second process with a changed file while the first runs"; sed 's/t_end = 0.5/t_end = 6.0/' b.toml > c.toml; ($R run --out q c.toml > c1.log 2>&1 & sleep 1.0; sed -i 's/t_end = 6.0/t_end = 6.0\ndissipation = 0.1/; s/every = 0.25/every = 0.5/' c.toml; $R run --out q c.toml > c2.log 2>&1 & wait); grep -v "t = " c1.log | tail -2; echo ".."; grep -v "t = " c2.log | tail -2
