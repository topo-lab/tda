"""Keep upstream algorithm intact; replace four output sites with a vector collector."""
import pathlib,sys,re
s=pathlib.Path(sys.argv[1]).read_text()
replacements={
'std::cout << " [0," << get_diameter(e) << ")" << std::endl;':'collected.insert(collected.end(),{0.,0.,double(get_diameter(e))});',
'std::cout << " [0, )" << std::endl;':'collected.insert(collected.end(),{0.,0.,INFINITY});',
'std::cout << " [" << diameter << "," << death << ")" << std::endl;':'collected.insert(collected.end(),{double(dim),double(diameter),double(death)});',
'std::cout << " [" << diameter << ", )" << std::endl;':'collected.insert(collected.end(),{double(dim),double(diameter),INFINITY});'}
for old,new in replacements.items():
 assert s.count(old)==1,old
 s=s.replace(old,new)
s=re.sub(r'std::cout << "persistence intervals in dim [^;]+;',r'(void)0;',s)
# Upstream function-static enumerators retain a reference to their first engine.
# Recreate each once per call, retaining intra-call scratch reuse, not once per simplex.
for typ,var,init in [('simplex_boundary_enumerator','facets','0, *this'),('simplex_coboundary_enumerator','cofacets','*this')]:
 old=f"static {typ} {var}({init});"
 new=f"static size_t seen=0; static std::unique_ptr<{typ}> cache; if(seen!=cross_epoch){{cache=std::make_unique<{typ}>({init});seen=cross_epoch;}} auto& {var}=*cache;"
 s=s.replace(old,new)
pathlib.Path(sys.argv[2]).write_text(s)
