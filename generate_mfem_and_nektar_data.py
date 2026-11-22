import os,tarfile,urllib.request
from third_party.get_max_cpus.py_codes.get_max_cpus import get_max_cpus
from third_party.run_command.run_command import run_command
from t1_start_c_code import build_mfem

silent_build=False
build_max_cpus=get_max_cpus(8)

def outputs_are_newer_than_script(output_paths):
    script_mtime=os.path.getmtime(__file__)
    return all(os.path.exists(path) and os.path.getmtime(path)>script_mtime for path in output_paths)

# MFEM的两个例子各生成一份小数据，放在项目的data/mfem下。已有数据时不重新生成，保证和论文用的数据一致
mfem_examples=[("ex0","--order 20",["sol.gf","mesh.mesh"]),("ex1","--order 4",["sol.gf","refined.mesh"])]
if not all(os.path.exists(os.path.join("data/mfem",name,output)) for name,_,outputs in mfem_examples for output in outputs):
    build_mfem(build_max_cpus,silent_build)
    run_command(f"cmake --build build/mfem_build --target ex0 ex1 --parallel {build_max_cpus}",silent=silent_build)
    mfem_examples_path="build/mfem_build/examples"
    for name,arguments,outputs in mfem_examples:
        output_path=os.path.join("data/mfem",name)
        os.makedirs(output_path,exist_ok=True)
        run_command(f"./{name} {arguments}",cwd=mfem_examples_path)
        for output in outputs:
            os.replace(os.path.join(mfem_examples_path,output),os.path.join(output_path,output))

flow_stability_url="http://doc.nektar.info/tutorials/5.10.0/flow-stability/cylinder/flow-stability-cylinder.tar.gz"
flow_stability_path="third_party/flow-stability-cylinder"
flow_stability_archive_path="third_party/flow-stability-cylinder.tar.gz"
if not os.path.exists(flow_stability_path):
    os.makedirs("third_party",exist_ok=True)
    if not os.path.exists(flow_stability_archive_path):
        urllib.request.urlretrieve(flow_stability_url,flow_stability_archive_path)
    with tarfile.open(flow_stability_archive_path,"r:gz") as archive:
        archive.extractall("third_party")

nektar_source_path="third_party/nektar++"
nektar_build_path="build/nektar++_build"
nektar_install_path="install/nektar++_install"
os.makedirs(nektar_build_path,exist_ok=True)
run_command(f"cmake -S \"{nektar_source_path}\" -B \"{nektar_build_path}\" "
            f"-DCMAKE_INSTALL_PREFIX=\"{nektar_install_path}\" -DCMAKE_BUILD_TYPE=Release "
            "-DNEKTAR_BUILD_DEMOS=OFF -DNEKTAR_BUILD_SOLVERS=OFF "
            "-DNEKTAR_BUILD_UNIT_TESTS=OFF -DNEKTAR_BUILD_TESTS=OFF "
            "-DNEKTAR_BUILD_UTILITIES=ON -DNEKTAR_UTILITY_NEKMESH=OFF "
            "-DNEKTAR_UTILITY_FIELDCONVERT=ON -DNEKTAR_USE_SCOTCH=OFF "
            "-DNEKTAR_USE_METIS=OFF",
            silent=silent_build)
run_command(f"cmake --build \"{nektar_build_path}\" --target FieldConvert --parallel {build_max_cpus}",
            silent=silent_build)
run_command(f"cmake --install \"{nektar_build_path}\"",silent=silent_build)

field_convert_path=os.path.join(nektar_install_path,"bin","FieldConvert")
cylinder_base_path=os.path.join(flow_stability_path,"tutorial","base","Cylinder-Base")
cylinder_base_xml_path=cylinder_base_path+".xml"
cylinder_base_fld_path=cylinder_base_path+".fld"
cylinder_base_vtu_path=cylinder_base_path+".vtu"
cylinder_base_inputs=[cylinder_base_xml_path,cylinder_base_fld_path]
vtu_is_current=(outputs_are_newer_than_script([cylinder_base_vtu_path]) and
                os.path.getmtime(cylinder_base_vtu_path)>max(os.path.getmtime(path) for path in cylinder_base_inputs))
if not vtu_is_current:
    run_command(f"\"{field_convert_path}\" --force-output \"{cylinder_base_xml_path}\" "
                f"\"{cylinder_base_fld_path}\" \"{cylinder_base_vtu_path}\"")
