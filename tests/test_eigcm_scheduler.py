import tempfile
import unittest
from pathlib import Path

import eigcm_scheduler as es


class SchedulerTests(unittest.TestCase):
    def make_case(self, tensor=True):
        temp = tempfile.TemporaryDirectory()
        root = Path(temp.name)
        representation = "TensorTree4" if tensor else "Columns"
        (root / "device.xml").write_text(
            """<?xml version="1.0"?>
<WindowElement><Optical><Layer><DataDefinition>
<IncidentDataStructure>{}</IncidentDataStructure>
</DataDefinition><WavelengthData><WavelengthDataBlock>
<AngleBasis>LBNL/Shirley-Chiu</AngleBasis>
</WavelengthDataBlock></WavelengthData></Layer></Optical></WindowElement>
""".format(representation),
            encoding="utf-8",
        )
        (root / "materials.rad").write_text(
            """void BSDF prism
6 0 device.xml 0 0 1 .
0
0
void metal reflector
0
0
5 0.7 0.7 0.7 0.25 0.01
void trans diffuser
0
0
7 0.6 0.6 0.6 0.05 0.08 0.7 0.2
""",
            encoding="utf-8",
        )
        (root / "black.rad").write_text(
            "void plastic black\n0\n0\n5 0 0 0 0 0\n", encoding="utf-8"
        )
        (root / "scene.rad").write_text(
            """prism polygon window
0
0
12 0 0 0 1 0 0 1 1 0 0 1 0
reflector polygon mirror_surface
0
0
12 0 0 0 1 0 0 1 0 1 0 0 1
diffuser polygon diffusing_window
0
0
12 0 0 0 0 1 0 0 1 1 0 0 1
""",
            encoding="utf-8",
        )
        (root / "open.rad").write_text((root / "scene.rad").read_text(), encoding="utf-8")
        (root / "views.txt").write_text("0 0 1 0 1 0\n1 0 1 0 1 0\n", encoding="utf-8")
        for name in ("weather.wea", "sky.rad", "receiver.rad"):
            (root / name).write_text("placeholder\n", encoding="utf-8")
        config = root / "case.cfg"
        config.write_text(
            """[scene]
out = {root}/out
views = {root}/views.txt
nview = auto
nproc = 4
weather = {root}/weather.wea
sky_receiver = {root}/sky.rad
materials = {root}/materials.rad
black_materials = {root}/black.rad
scene = {root}/scene.rad

[workflow]
quality = balanced
directlobecontrast = auto
specularcontrast = auto
bsdf_matrix = auto
ttsuncontrast = auto
ev_strategy = auto

[radiance]
mf = 1

[bsdf]

[windowgroup:main]
receiver = {root}/receiver.rad
mode = bsdf
xml = {root}/device.xml
open_scene = {root}/open.rad
open_materials = {root}/materials.rad
open_black_materials = {root}/black.rad
""".format(root=root.as_posix()),
            encoding="utf-8",
        )
        return temp, config

    def test_worker_budgets_for_windows_pairs(self):
        temp, config = self.make_case()
        self.addCleanup(temp.cleanup)
        for count, enabled in [(1, True), (5, True), (8, True), (8, False)]:
            settings = es.Settings(str(config), ["scene.nproc=" + str(count),
                                   "runtime.parallel_pairs=" + str(enabled)])
            steps = {s.step_id: s for s in es.build_plan(settings).steps}
            paired = es.os.name == "nt" and enabled and count > 1
            for name, numbers in [("open_daylight_main", [count - 1, 1]),
                                  ("view_main", [count // 2] * 2)]:
                step = steps[name]
                workers = [int(x) for x in es.re.findall(r" -n (\d+)", step.command)]
                self.assertEqual(workers, numbers if paired else [count, count])
                self.assertEqual(step.pipeline_groups, (2,) if paired else ())
            for step in steps.values():
                if step.pipeline_groups:
                    self.assertEqual(len(step.command.replace("\\\n", " ").splitlines()),
                                     sum(step.pipeline_groups))
                    self.assertTrue(paired)

    def test_tensor_tree_selects_all_specialized_branches(self):
        temp, config = self.make_case(tensor=True)
        self.addCleanup(temp.cleanup)
        settings = es.Settings(str(config))
        detection = es.inspect_scene(settings)
        groups = es.read_window_groups(settings, detection)
        decision = es.choose_workflow(settings, detection, groups)
        self.assertTrue(detection.has_tensortree)
        self.assertTrue(decision.directlobecontrast)
        self.assertTrue(decision.specularcontrast)
        self.assertTrue(decision.bsdf_matrix)
        self.assertTrue(decision.ttsuncontrast)
        self.assertEqual(decision.ev_strategy, "bsdf_sun")
        self.assertEqual(detection.normal_reference, "nearest viewpoint")
        self.assertEqual(detection.normal_reference_count, 2)

    def test_cross_term_files_match_active_estimators(self):
        temp, config = self.make_case(tensor=True)
        self.addCleanup(temp.cleanup)
        for enabled in (True, False):
            settings = es.Settings(str(config), ["dcglare2.cross_terms=" + str(enabled)])
            plan = es.build_plan(settings)
            evaluation = next(step for step in plan.steps if step.step_id == "dcglare2")
            files = []
            for step in plan.steps:
                if step.step_id in {"directlobecontrast", "specularcontrast", "ttsuncontrast"}:
                    samples = [path for path in step.outputs if path.endswith(".cross")]
                    self.assertEqual(len(samples), int(enabled))
                    self.assertEqual("--cross-term-output" in step.command, enabled)
                    files.extend(samples)
            self.assertEqual(len(files), 3 if enabled else 0)
            self.assertEqual(evaluation.command.count("-wCrossTermSamples"), len(files))
            self.assertEqual([p for p in evaluation.inputs if p.endswith(".cross")], files)
            for path in files:
                self.assertIn(es.q(path), evaluation.command)

    def test_viewpoint_parser_accepts_numeric_and_radiance_view_lines(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        views = Path(temp.name) / "views.txt"
        views.write_text(
            "# comment\n0 1 2 0 1 0\nrvu -vp 3 4 5 -vd 0 1 0\ninvalid\n",
            encoding="utf-8",
        )
        positions, warnings = es.read_view_positions(str(views))
        self.assertEqual(positions, [(0.0, 1.0, 2.0), (3.0, 4.0, 5.0)])
        self.assertEqual(len(warnings), 1)

    def test_nearest_viewpoint_orients_disconnected_room_windows(self):
        material = es.Primitive("void", "glass", "glazing", [], [], [0.9, 0.9, 0.9], "")
        first = es.Primitive(
            "glazing",
            "polygon",
            "window_a",
            [],
            [],
            [0, 0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1],
            "",
        )
        second = es.Primitive(
            "glazing",
            "polygon",
            "window_b",
            [],
            [],
            [10, 0, 0, 10, 1, 0, 10, 1, 1, 10, 0, 1],
            "",
        )
        surfaces = es.detect_fenestration_surfaces(
            [material, first, second],
            False,
            view_positions=[(1, 0.5, 0.5), (11, 0.5, 0.5)],
        )
        self.assertEqual([surface.normal for surface in surfaces], [(1.0, 0.0, 0.0)] * 2)

    def test_explicit_interior_point_overrides_viewpoints(self):
        material = es.Primitive("void", "glass", "glazing", [], [], [0.9, 0.9, 0.9], "")
        window = es.Primitive(
            "glazing",
            "polygon",
            "window",
            [],
            [],
            [0, 0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1],
            "",
        )
        surfaces = es.detect_fenestration_surfaces(
            [material, window],
            False,
            interior_point=(-1, 0.5, 0.5),
            view_positions=[(1, 0.5, 0.5)],
        )
        self.assertEqual(surfaces[0].normal, (-1.0, 0.0, 0.0))

    def test_plan_contains_ordered_outputs(self):
        temp, config = self.make_case(tensor=True)
        self.addCleanup(temp.cleanup)
        plan = es.build_plan(es.Settings(str(config)))
        ids = [step.step_id for step in plan.steps]
        self.assertEqual(plan.nview, 2)
        self.assertIn("directlobecontrast", ids)
        self.assertIn("ttsuncontrast", ids)
        self.assertIn("specularcontrast", ids)
        self.assertEqual(sum(step_id.startswith("bsdf_resample_") for step_id in ids), 1)
        self.assertLess(ids.index("weather"), ids.index("dcglare2"))
        self.assertTrue(plan.steps[-1].outputs[0].endswith("dgp_annual.mtx"))
        self.assertEqual(Path(plan.execution_dir), Path(temp.name))
        self.assertIn("cd {}".format(es.q(plan.execution_dir)), es.render_shell_script(plan))

    def test_forced_disable_is_respected(self):
        temp, config = self.make_case(tensor=True)
        self.addCleanup(temp.cleanup)
        settings = es.Settings(
            str(config),
            [
                "workflow.directlobecontrast=false",
                "workflow.specularcontrast=false",
                "workflow.ttsuncontrast=false",
            ],
        )
        detection = es.inspect_scene(settings)
        decision = es.choose_workflow(
            settings, detection, es.read_window_groups(settings, detection)
        )
        self.assertFalse(decision.directlobecontrast)
        self.assertFalse(decision.specularcontrast)
        self.assertFalse(decision.ttsuncontrast)

    def test_background_only_does_not_subtract_direct_terms(self):
        temp, config = self.make_case(tensor=True)
        self.addCleanup(temp.cleanup)
        root = Path(temp.name)
        for name in ("tds_total.mtx", "tds_direct.mtx"):
            (root / name).write_text("placeholder\n", encoding="utf-8")
        settings = es.Settings(
            str(config),
            [
                "workflow.directlobecontrast=false",
                "workflow.specularcontrast=false",
                "workflow.bsdf_matrix=false",
                "workflow.ttsuncontrast=false",
                "windowgroup:main.mode=precomputed",
                "windowgroup:main.tds_total={}".format((root / "tds_total.mtx").as_posix()),
                "windowgroup:main.tds_direct={}".format((root / "tds_direct.mtx").as_posix()),
            ],
        )
        plan = es.build_plan(settings)
        background = next(step for step in plan.steps if step.step_id == "ev_background")
        evaluation = next(step for step in plan.steps if step.step_id == "dcglare2")
        self.assertNotIn("+ -s -1", background.command.splitlines()[-1])
        self.assertNotIn("-wVDirect", evaluation.command)

    def window_settings(self, polygons, *options):
        temp, config = self.make_case()
        self.addCleanup(temp.cleanup)
        (config.parent / "scene.rad").write_text(
            "".join(f"{name}\n0\n0\n12 {coords}\n" for name, coords in polygons),
            encoding="utf-8",
        )
        return es.Settings(str(config), ["auto_window_groups.interior_point=0 5 1", *options])

    def automatic_members(self, settings):
        groups = es.discover_window_groups(settings, es.inspect_scene(settings))
        self.assertEqual(len({g.receiver for g in groups}), len(groups))
        return sorted(g.surface_names for g in groups)

    def test_coplanar_windows_can_be_far_apart_but_offsets_cannot_chain(self):
        polygons = [
            ("diffuser polygon a", "0 0 0 1 0 0 1 0 1 0 0 1"),
            ("diffuser polygon b", "20 0 0 21 0 0 21 0 1 20 0 1"),
            ("diffuser polygon c", "2 .01 0 3 .01 0 3 .01 1 2 .01 1"),
            ("diffuser polygon d", "4 -.005 0 5 -.005 0 5 -.005 1 4 -.005 1"),
        ]
        settings = self.window_settings(polygons)
        self.assertEqual(self.automatic_members(settings), [["a", "b", "c"], ["d"]])
        strict = self.window_settings(polygons, "auto_window_groups.plane_tolerance=0")
        self.assertEqual(self.automatic_members(strict), [["a", "b"], ["c"], ["d"]])
        # The fixture's explicit group still takes priority in auto mode.
        groups = es.read_window_groups(settings, es.inspect_scene(settings))
        self.assertEqual([g.name for g in groups], ["main"])

    def test_tilt_and_plane_distance_are_independent_limits(self):
        # Stacked panes with aligned centres. The upper pane tilts around z.
        base = ("diffuser polygon a", "0 0 0 .5 0 0 .5 0 1 0 0 1")
        tilted = ("diffuser polygon b", "0 -.006 2 .5 .006 2 .5 .006 3 0 -.006 3")
        panes = [base, tilted]
        self.assertEqual(self.automatic_members(self.window_settings(panes)), [["a"], ["b"]])
        relaxed = self.window_settings(panes, "auto_window_groups.orientation_tolerance_deg=2")
        self.assertEqual(self.automatic_members(relaxed), [["a", "b"]])
        # At < 1 degree the wide pane still extends beyond the 1 cm plane limit.
        wide = "-1 -.015 2 1.5 .015 2 1.5 .015 3 -1 -.015 3"
        for name in ("b", "0"):  # Test both orders relative to 'a'.
            pair = [base, ("diffuser polygon " + name, wide)]
            self.assertEqual(len(self.automatic_members(self.window_settings(pair))), 2)

    def test_folded_chain_can_be_bridged_by_last_pane(self):
        # The middle pane z connects the two end panes after both were read.
        panes = [
            ("diffuser polygon a", "0 0 0 4 0 0 4 0 2 0 0 2"),
            ("diffuser polygon b", "8 .024 0 12 .072 0 12 .072 2 8 .024 2"),
            ("diffuser polygon z", "4 0 0 8 .024 0 8 .024 2 4 0 2"),
        ]
        self.assertEqual(self.automatic_members(self.window_settings(panes)), [["a", "b", "z"]])
        # The isolated window shares a plane with a alone.
        panes.append(("diffuser polygon c", "30 0 0 32 0 0 32 0 2 30 0 2"))
        self.assertEqual(
            self.automatic_members(self.window_settings(panes)), [["a", "b", "z"], ["c"]]
        )

    def test_folded_chain_limits_total_turn_even_when_bridging(self):
        panes = [
            ("diffuser polygon a", "0 0 0 4 0 0 4 0 2 0 0 2"),
            ("diffuser polygon b", "8 .04 0 12 .12 0 12 .12 2 8 .04 2"),
            ("diffuser polygon z", "4 0 0 8 .04 0 8 .04 2 4 0 2"),
        ]
        groups = self.automatic_members(self.window_settings(panes))
        self.assertEqual(len(groups), 2)
        self.assertFalse(any("a" in group and "b" in group for group in groups))
        relaxed = self.window_settings(panes, "auto_window_groups.orientation_tolerance_deg=2")
        self.assertEqual(self.automatic_members(relaxed), [["a", "b", "z"]])

    def test_only_shared_segments_allow_non_coplanar_windows(self):
        base = ("diffuser polygon a", "0 0 0 4 0 0 4 0 2 0 0 2")
        for label, coords, count in (
            ("partial", "4 0 1 8 .04 1 8 .04 3 4 0 3", 1),
            ("corner", "4 0 2 8 .04 2 8 .04 4 4 0 4", 2),
            ("gap", "4 .001 0 8 .041 0 8 .041 2 4 .001 2", 2),
            ("crossing", "2 -.02 1 6 .02 1 6 .02 3 2 -.02 3", 2),
            ("sharp", "4 0 0 8 .08 0 8 .08 2 4 0 2", 2),
        ):
            with self.subTest(label=label):
                settings = self.window_settings([base, ("diffuser polygon b", coords)])
                self.assertEqual(len(self.automatic_members(settings)), count)
        other = ("prism polygon b", "4 0 0 8 .04 0 8 .04 2 4 0 2")
        self.assertEqual(len(self.automatic_members(self.window_settings([base, other]))), 2)

    def test_coplanar_materials_and_bsdf_sides_are_separate(self):
        settings = self.window_settings([
            ("diffuser polygon a", "0 0 0 1 0 0 1 0 1 0 0 1"),
            ("prism polygon b", "2 0 0 3 0 0 3 0 1 2 0 1"),
            ("prism polygon c", "4 0 1 5 0 1 5 0 0 4 0 0"),
            ("prism polygon d", "6 0 0 7 0 0 7 0 1 6 0 1"),
        ])
        self.assertEqual(self.automatic_members(settings), [["a"], ["b", "d"], ["c"]])

    def test_invalid_group_tolerances(self):
        for option in (
            "plane_tolerance=-1",
            "plane_tolerance=nan",
            "plane_tolerance=inf",
            "orientation_tolerance_deg=nan",
        ):
            with self.subTest(option=option):
                settings = self.window_settings([], "auto_window_groups." + option)
                with self.assertRaisesRegex(es.SchedulerError, option.split("=")[0]):
                    self.automatic_members(settings)

    def test_select_apertures_and_keep_unclaimed_same_material(self):
        settings = self.window_settings([
            ("diffuser polygon first", "0 0 0 1 0 0 1 0 1 0 0 1"),
            ("diffuser polygon second", "2 0 0 3 0 0 3 0 1 2 0 1"),
            ("diffuser polygon third", "4 0 0 5 0 0 5 0 1 4 0 1"),
            ("diffuser polygon blade", "0 1 0 1 1 0 1 1 1 0 1 1"),
        ], "windowgroup:south.surfaces=first,second", "auto_window_groups.surface_exclude=blade")
        settings.parser.remove_section("windowgroup:main")
        groups = es.read_window_groups(settings, es.inspect_scene(settings))
        self.assertEqual([(g.name, g.auto_detected, g.surface_names) for g in groups], [
            ("south", False, ["first", "second"]), ("south_2", True, ["third"])
        ])
        self.assertEqual(groups[0].mode, "geometry")
        self.assertEqual(groups[0].receiver_content.count(" polygon "), 2)
        settings.parser.set("auto_window_groups", "enabled", "false")
        self.assertEqual(len(es.read_window_groups(settings, es.inspect_scene(settings))), 1)

    def test_selected_bsdf_uses_material_and_open_scene_in_run_and_script(self):
        temp, config = self.make_case()
        self.addCleanup(temp.cleanup)
        settings = es.Settings(str(config), [
            "windowgroup:prism.surfaces=window", "auto_window_groups.open_scene=./open.rad"
        ])
        settings.parser.remove_section("windowgroup:main")
        plan = es.build_plan(settings)
        prism = next(g for g in plan.groups if g.name == "prism")
        self.assertEqual(prism.mode, "bsdf")
        self.assertEqual(Path(prism.xml), config.parent / "device.xml")
        self.assertEqual([Path(p) for p in prism.open_scene], [config.parent / "open.rad"])
        self.assertEqual(len(plan.groups), 2)
        self.assertIn(prism.receiver_content, es.render_shell_script(plan))
        es.write_generated_assets(plan)
        self.assertEqual(Path(prism.receiver).read_text(), prism.receiver_content)

    def test_bad_surface_selections_fail_before_running(self):
        temp, config = self.make_case()
        self.addCleanup(temp.cleanup)
        for option, reason in [
            ("windowgroup:main.surfaces=window", "either surfaces or receiver"),
            ("windowgroup:x.surfaces=missing", "unknown window polygon"),
            ("windowgroup:x.surfaces=window window", "already selected"),
            ("windowgroup:x.surfaces=window diffusing_window", "incompatible window optics"),
        ]:
            with self.subTest(option=option), self.assertRaisesRegex(es.SchedulerError, reason):
                es.build_plan(es.Settings(str(config), [option]))
        with self.assertRaisesRegex(es.SchedulerError, "already selected"):
            es.build_plan(es.Settings(str(config), [
                "windowgroup:x.surfaces=window", "windowgroup:y.surfaces=window"
            ]))

    def test_automatic_window_grouping_and_modes(self):
        temp, config = self.make_case(tensor=True)
        self.addCleanup(temp.cleanup)
        settings = es.Settings(
            str(config),
            [
                "auto_window_groups.enabled=true",
                "auto_window_groups.receiver_offset=0.02",
                "auto_window_groups.open_scene={}".format(
                    (Path(temp.name) / "open.rad").as_posix()
                ),
            ],
        )
        detection = es.inspect_scene(settings)
        groups = es.read_window_groups(settings, detection)
        automatic = [group for group in groups if group.auto_detected]
        self.assertGreaterEqual(len(automatic), 2)
        self.assertIn("bsdf", {group.mode for group in automatic})
        self.assertIn("geometry", {group.mode for group in automatic})
        self.assertTrue(all(group.receiver_content for group in automatic))
        self.assertTrue(
            any("#@rfluxmtx h=r1" in group.receiver_content for group in automatic)
        )


if __name__ == "__main__":
    unittest.main()
