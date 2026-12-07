-- Source-audited, deliberately incomplete graph; not proof of dead-code elimination.
-- QE revision 61569eb480231b649c47f631df9c5c83537df461.
-- Read-only CTE, executed in Layerbase DuckDB 1.5 repo-search-graphs.
WITH RECURSIVE edges(src,dst,kind,site) AS (VALUES
 ('do_phonon','initialize_ph','call','do_phonon.f90:100'),
 ('do_phonon','phescf','epsil','do_phonon.f90:104'),
 ('initialize_ph','phq_init','call','initialize_ph.f90:96'),
 ('phq_init','dvanqq','call','phq_init.f90:317'),
 ('phq_init','drho','call','phq_init.f90:318'),
 ('drho','compute_drhous','collinear','drho.f90:140'),
 ('compute_drhous','incdrhous','call','compute_drhous.f90:121'),
 ('drho','addusddens_pulay','call','drho.f90:250'),
 ('drho','iudrhous','write','drho.f90:255'),
 ('addusddens_pulay','becsumort','PAW write','addusddens_pulay.f90:219'),
 ('iudrhous','zstar_eu_us','read','zstar_eu_us.f90:172'),
 ('becsumort','zstar_eu_us','PAW read','zstar_eu_us.f90:293'),
 ('phescf','solve_e','call','phescf.f90:91'),
 ('solve_e','dvpsi_e','call','solve_e.f90:122'),
 ('solve_e','dfpt_kernel','call','solve_e.f90:133'),
 ('phescf','dielec','convt','phescf.f90:100'),
 ('phescf','zstar_eu','zeu','phescf.f90:108'),
 ('zstar_eu','zstar_eu_us','okvan','zstar_eu.f90:90')
), walk(root,node,path,sites,depth) AS (
 SELECT src,dst,[src,dst],[site],1 FROM edges WHERE src IN ('drho','phescf')
 UNION ALL
 SELECT w.root,e.dst,list_append(w.path,e.dst),list_append(w.sites,e.site),w.depth+1
 FROM walk w JOIN edges e ON w.node=e.src WHERE w.depth<7 AND NOT list_contains(w.path,e.dst)
)
SELECT root,node,path,sites FROM walk WHERE node IN ('incdrhous','zstar_eu_us','dielec','dfpt_kernel') ORDER BY root,node,path;
