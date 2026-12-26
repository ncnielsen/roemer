# Each wrong version against the project's own tests of that field, fastest first, until one fails ("seen by") or all pass ("NOT SEEN").
import subprocess,time,os
A='<SCRATCH>/areas/fields'
while not open(A+'/mut_times.txt').read().rstrip().endswith('done'): time.sleep(5)
base={}
for l in open(A+'/mut_times.txt'):
    p=l.split()
    if len(p)>5 and p[4].startswith('ok') and p[5]!='0': base[p[1]]=float(p[0])
P='fields::proca::tests::'; B='initial_data::boson_star::tests::'; E='initial_data::einstein_maxwell::tests::'; Z='spacetime::z4c_grid::tests::'; M='fields::maxwell::tests::'
G=[(range(1,15),[P+x for x in('initial_data_constraints_converge','right_hand_side_rotates_the_star','stable_star_stays_in_equilibrium','stable_star_converges','proca_star_run_file')]+['fields::superradiance::tests::massive_plane_wave_converges_at_fourth_order']),
 (range(21,29),[B+x for x in('adjusted_superposition_reduces_hamiltonian','boson_star_run_file','initial_data_constraints_converge','stable_star_converges','stable_star_stays_in_equilibrium','unstable_star_collapses')]+['run::registry::tests::boson_stars_through_the_registry','convergence_boson_star']),
 (range(31,36),['user_matter_scalar_field']),
 (range(41,49),[M+x for x in('cleaning_terms_on_a_curved_slice','em_matter_flat_limit_and_trace','plane_wave_in_tilted_coordinates')]+[E+x for x in('evolution_weak_field_limit_matches_linear_code','hamiltonian_residual_converges','momentum_data_satisfies_constraints')]+[Z+x for x in('maxwell_constraints_on_evolving_slice','maxwell_coupling_wiring','maxwell_plane_wave_on_z4c_grid')]+['maxwell_cleaning'])]
out=open(A+'/mut_results.txt','w')
for ks,ts in G:
    have=sorted((base[t],t) for t in ts if t in base); miss=[t for t in ts if t not in base]
    out.write('group: %d tests, %.0f s; without baseline: %s\n'%(len(have),sum(h[0] for h in have),miss)); out.flush()
    for k in ks:
        seen=None; n=0
        for s,t in have:
            cmd=[A+'/mut_'+t,'--test-threads=1'] if '::' not in t else [A+'/mut_lib_tests','--exact',t,'--test-threads=1']
            try: r=subprocess.run(['nice']+cmd,cwd=A+'/mut/solver',env=dict(os.environ,RAYON_NUM_THREADS='1',FLD_MUT=str(k)),capture_output=True,text=True,timeout=300)
            except subprocess.TimeoutExpired: seen='(time out) '+t; break
            n+=1
            if r.returncode!=0: seen=t; break
        out.write('%d %s\n'%(k,('seen by '+seen) if seen else 'NOT SEEN by %d tests'%n)); out.flush()
out.write('done\n'); out.close()
