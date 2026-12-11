"""Exercise the compiled actuator-line element in serial and with MPI."""

import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest


def write_dictionary(path, contents):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        "FoamFile { version 2.0; format ascii; class dictionary; object "
        + path.name
        + "; }\n"
        + contents
    )


def run_checked(command):
    result = subprocess.run(command, capture_output=True, text=True, timeout=60)
    if result.returncode:
        raise RuntimeError(f"{command[0]} failed:\n{result.stdout}{result.stderr}")
    return result


def build_mesh(case):
    write_dictionary(case / "system/controlDict", """
application testActuatorLineElement;
startFrom startTime; startTime 0; stopAt endTime; endTime 1; deltaT 1;
writeControl timeStep; writeInterval 1;
""")
    write_dictionary(case / "system/blockMeshDict", """
scale 1;
vertices ((-1 -1 -1) (1 -1 -1) (1 1 -1) (-1 1 -1)
          (-1 -1 1) (1 -1 1) (1 1 1) (-1 1 1));
blocks (hex (0 1 2 3 4 5 6 7) (32 32 32) simpleGrading (1 1 1));
edges ();
boundary (walls { type wall; faces ((0 4 7 3) (1 2 6 5) (0 1 5 4)
                                  (3 7 6 2) (0 3 2 1) (4 5 6 7)); });
mergePatchPairs ();
""")
    write_dictionary(case / "system/fvSchemes", """
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
""")
    write_dictionary(case / "system/fvSolution", "solvers {}\n")
    write_dictionary(case / "system/decomposeParDict", """
numberOfSubdomains 2;
method simple;
simpleCoeffs { n (2 1 1); delta 0.001; }
""")
    write_dictionary(case / "constant/transportProperties", "nu [0 2 -1 0 0 0 0] 1e-5;\n")
    write_dictionary(case / "constant/epsilonSettings", """
chordBasedGaussianRadiusCoeffs { bladeEpsilonFactor 0.5; }
""")
    run_checked(["blockMesh", "-case", str(case)])
    return case


def run_element(executable, mesh_case, tmp_path, parallel, coefficients, expected, option=None):
    case = tmp_path / "case"
    shutil.copytree(mesh_case, case)
    write_dictionary(case / "constant/EVMsettings", """
distance 1.5; length 5; numEVMPoints 5;
""" + coefficients)
    write_dictionary(case / "constant/elementProperties", """
position (0.037 0.013 0.021);
chordLength 0.2; chordDirection (-1 0 0); chordRefDirection (-1 0 0);
chordMount 0.25; spanLength 0.2; spanDirection (0 0 1); thickness 0.12;
freeStreamVelocity (10 -2 0); bladeElementPitch 0; bladeChordMax 0.2;
rootDistance 0.5; aspectRatio 5; averageChordLength 0.2; bladeRadius 1;
bladePointRadius (0.5); numOfElement 0;
velocitySampleRadius 2; nVelocitySamples 16; writePerf false;
velEvalType integral; forceProjType gaussianPlanar;
gaussianRadiusType chordBasedGaussianRadius;
profileName linear;
profileData { data ((-180 -18 0.02 0) (0 0 0.02 0) (180 18 0.02 0)); }
""" + f"expectedKevm {expected[0]}; expectedKevmCd {expected[1]};\n")
    command = [executable, "-case", str(case)]
    if parallel:
        run_checked(["decomposePar", "-case", str(case), "-no-fields"])
        command = ["mpirun", "--oversubscribe", "-np", "2"] + command + ["-parallel"]
    if option:
        command.append(option)
    return subprocess.run(command, capture_output=True, text=True, timeout=60)


class TestActuatorLineElement(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        source = Path(__file__).parent / "actuatorLineElement"
        subprocess.run(["wmake", str(source.resolve())], check=True)
        cls.executable = str(Path(os.environ["FOAM_USER_APPBIN"]) / "testActuatorLineElement")
        cls.workspace = tempfile.TemporaryDirectory(prefix="actuator-element-tests-")
        cls.addClassCleanup(cls.workspace.cleanup)
        cls.mesh_case = build_mesh(Path(cls.workspace.name) / "mesh")

    def run_case(self, parallel, coefficients="", expected=(1.2553, 0.0552), option=None):
        with tempfile.TemporaryDirectory(dir=self.workspace.name) as directory:
            return run_element(
                self.executable, self.mesh_case, Path(directory), parallel,
                coefficients, expected, option,
            )

    def test_projection_and_sampling(self):
        configurations = [
            ("", (1.2553, 0.0552)),
            ("Kevm 2.5106;", (2.5106, 0.1104)),
            ("Kevm 100; KevmCd 0.3;", (100, 0.3)),
            ("Kevm 0;", (0, 0)),
        ]
        for parallel in (False, True):
            for coefficients, expected in configurations:
                with self.subTest(parallel=parallel, coefficients=coefficients):
                    result = self.run_case(parallel, coefficients, expected)
                    self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                    self.assertIn("Actuator-line element regression checks passed", result.stdout)

    def test_invalid_inputs(self):
        configurations = [
            ("-missingSamples", "No valid inflow velocity samples"),
            ("-invalidSpan", "gaussianPlanar requires a positive projection width"),
        ]
        for parallel in (False, True):
            for option, message in configurations:
                with self.subTest(parallel=parallel, option=option):
                    result = self.run_case(parallel, option=option)
                    self.assertNotEqual(result.returncode, 0)
                    self.assertIn(message, result.stdout + result.stderr)


if __name__ == "__main__":
    unittest.main()
