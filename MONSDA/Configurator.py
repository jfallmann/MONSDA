#! /usr/bin/env python3

import argparse
import copy
import datetime
import glob
import json
import operator
import os
import pickle
import re
import readline
import sys
from collections import defaultdict
from functools import reduce

from snakemake.common.configfile import load_configfile

from MONSDA.Logger import *
from MONSDA.extras.PostDE import load_postde_config, POSTDE_DEFAULTS

from . import _version

__version__ = _version.get_versions()["version"]

try:
    pythonversion = f"python{str(sys.version_info.major)}.{str(sys.version_info.minor)}"
    installpath = os.path.dirname(__file__).replace(
        os.sep.join(["lib", pythonversion, "site-packages", "MONSDA"]), "share"
    )
except Exception:
    installpath = os.getcwd()

configpath = os.path.join(installpath, "MONSDA", "configs")
current_path = os.getcwd()

template = load_configfile(os.sep.join([configpath, "template_base_commented.json"]))
none_workflow_keys = ["WORKFLOWS", "BINS", "MAXTHREADS", "SETTINGS", "VERSION"]
comparable_workflows = ["DE", "DEU", "DAS", "DTU", "PEAKS"]
quantifying_workflows = ["COUNTING"]
IP_workflows = ["PEAKS"]
index_prefix_workflows = ["MAPPING"]
# steps reading quantified tables instead of FASTQ, same as Params.TABLE_STEPS
# (not imported: importing Params sets up logging in the working directory).
# Their conditions are proteomics leaves marked by MASSSPEC in SETTINGS.
table_workflows = ["DAP"]
massspec_chemistries = ["TMT"]  # Params.MASSSPEC_SUPPORTED


parser = argparse.ArgumentParser(
    description="Helper to create or manipulate configuration file or project folder used for workflow processing with MONSDA"
)
parser.add_argument(
    "-t",
    "--test",
    action="store_true",
    default=False,
    help="running in test-mode for showing interim results to copy",
)

parser.add_argument(
    "-s",
    "--session",
    type=str,
    default=False,
    help="load unfinished config session to continue",
)

parser.add_argument(
    "-c",
    "--config",
    type=str,
    default=False,
    help="takes configuration file to modify",
)

parser.add_argument(
    "--samplesheet",
    type=str,
    default=False,
    help="CSV or TSV samplesheet to populate SETTINGS and condition tree for new configs/projects",
)

args = parser.parse_args()


class NestedDefaultDict(defaultdict):
    def __init__(self, *args, **kwargs):
        super(NestedDefaultDict, self).__init__(NestedDefaultDict, *args, **kwargs)

    def __reduce__(self):
        return (type(self), (), None, None, iter(self.items()))


class PROJECT:
    def __init__(self):
        self.mode = ""
        self.name = ""
        self.unfinished_config = "unfinished_config.pkl"
        self.current_func = ""
        self.current_func_arg = None
        self.current_wf = []
        self.finished_maplists = []
        self.finished_settings = []
        self.finished_set_keys = []
        self.finished_set_maplists = []
        self.subname = ""
        self.path = ""
        self.cores = 1
        self.baseDict = NestedDefaultDict()
        self.commentsDict = NestedDefaultDict()
        self.conditionsDict = NestedDefaultDict()
        self.samplesDict = NestedDefaultDict()
        # seq/strand info per condition ("A:B:C" -> {"seq": ..., "strand": ...})
        # for sample-assignment paths (e.g. SRA) that don't populate samplesDict.
        self.sequencingDict = {}
        self.workflowsDict = NestedDefaultDict()
        self.settingsDict = NestedDefaultDict()
        self.settingsList = []
        self.postde = {"enabled": False}
        # proteomics (MASSSPEC, DAP) conditions as "A:B:C", no FASTQ
        self.tableConditions = []


class GUIDE:
    def __init__(self):
        self.answer = ""
        self.toclear = 0
        self.testing = False

    def clear(self, number=None):
        if not number:
            number = self.toclear
        CURSOR_UP_ONE = "\x1b[1A"
        ERASE_LINE = "\x1b[2K"
        for i in range(number):
            print(CURSOR_UP_ONE + ERASE_LINE + CURSOR_UP_ONE)
        self.toclear = 0

    def display(
        self, options=None, question=None, proof=None, spec=None, whitespace=False
    ):
        if options:
            space = 0
            for k, v in options.items():
                if len(str(k)) >= space:
                    space = len(str(k))
            for k, v in options.items():
                prYellow(f"   {k}{' '*(space+2-len(str(k)))}>  {v}")
                guide.toclear += 1
        if question:
            print("\n" + bold_color.BOLD + question + bold_color.END)
            guide.toclear += 1
        self.proof_input(whitespace, proof, spec)

    def proof_input(self, whitespace, proof=None, spec=None):
        unallowed_characters = []
        while True:
            if spec:
                a = rlinput(">>> ", spec)
            else:
                if whitespace:
                    a = input(">>> ").strip()
                else:
                    a = input(">>> ").strip().replace(" ", "")
            if a == "exit":
                if project.current_func:
                    pickle_unfinished(project.current_func)
                    file = os.path.join(
                        current_path,
                        "unfinished_config.pkl",
                    )
                    print(
                        "\n\nYour entries has been saved. Continue your Session with\n"
                    )
                    prGreen(f"   monsda_configure -s {file}\n\n")
                exit()

            if any(x in unallowed_characters for x in a):
                safe = self.toclear
                self.clear(2)
                self.toclear = safe
                prRed("You used forbidden letters, try again")
                continue

            if proof == None:
                self.answer = a
                break
            elif proof == "only_numbers":
                try:
                    [float(x) for x in a.split(",")]
                    self.answer = a
                    break
                except ValueError:
                    self.clear(2)
                    prRed("please enter integer or float")
                    continue
            elif "end_exist_" in proof:
                if not a:
                    self.answer = a
                    break
                endings = proof.replace("end_exist_", "").split("|")
                if not any(a.endswith(ending) for ending in endings):
                    self.clear(2)
                    prRed(f"Nope, file has to end with '{' or '.join(endings)}'")
                    continue
                elif not os.path.isfile(a):
                    self.clear(2)
                    prRed(f"Nope, '{a}' doesn't exist")
                    continue
                else:
                    self.answer = a
                    break
            else:
                if any(x not in proof for x in a.split(",")) and not any(
                    "-" in x for x in a.split(",")
                ):
                    safe = self.toclear
                    self.clear(2)
                    self.toclear = safe
                    prRed(f"available are: {proof}")
                    continue
                else:
                    self.answer = a
                break


class bold_color:
    PURPLE = "\033[95m"
    CYAN = "\033[96m"
    DARKCYAN = "\033[36m"
    BLUE = "\033[94m"
    GREEN = "\033[92m"
    YELLOW = "\033[93m"
    RED = "\033[91m"
    BOLD = "\033[1m"
    UNDERLINE = "\033[4m"
    END = "\033[0m"


## PRINTERS
def prRed(skk):
    print("\033[91m{}\033[00m".format(skk))


def prGreen(skk):
    print("\033[92m{}\033[00m".format(skk))


def prYellow(skk):
    print("\033[93m{}\033[00m".format(skk))


def prLightPurple(skk):
    print("\033[94m{}\033[00m".format(skk))


def prPurple(skk):
    print("\033[95m{}\033[00m".format(skk))


def prCyan(skk):
    print("\033[96m{}\033[00m".format(skk))


def prLightGray(skk):
    print("\033[97m{}\033[00m".format(skk))


def print_dict(dict, indent=6, col=None, gap=""):
    if col == "Cyan":
        for line in json.dumps(dict, indent=indent).split("\n"):
            guide.toclear += 1
            prCyan(gap + line)
    else:
        for line in json.dumps(dict, indent=indent).split("\n"):
            guide.toclear += 1
            print(gap + line)


## DICT MANIPULATORS
def get_by_path(root, items):
    """Access a nested object in root by item sequence."""
    return reduce(operator.getitem, items, root)


def set_by_path(root, items, value):
    """Set a value in a nested object in root by item sequence."""
    if isinstance(get_by_path(root, items[:-1])[items[-1]], list):
        gp = get_by_path(root, items[:-1])[items[-1]]
        gp.append(value)
    else:
        get_by_path(root, items[:-1])[items[-1]] = value


def del_by_path(root, items):
    """Delete a key-value in a nested object in root by item sequence."""
    if isinstance(get_by_path(root, items[:-1])[items[-1]], str):
        get_by_path(root, items[:-1])[items[-1]] = ""
    else:
        del get_by_path(root, items[:-1])[items[-1]]


def setInDict(dataDict, maplist, value):
    first, rest = maplist[0], maplist[1:]
    if rest:
        try:
            if not isinstance(dataDict[first], dict):
                dataDict[first] = {}
        except KeyError:
            dataDict[first] = {}
        setInDict(dataDict[first], rest, value)
    else:
        try:
            if isinstance(dataDict[first], list):
                dataDict[first].append(value)
            else:
                dataDict[first] = value
        except (KeyError, TypeError, AttributeError):
            dataDict[first] = value


def get_conditions_from_dict(root, keylist=[]):
    for k, v in root.items():
        keylist.append(
            k,
        )
        if not v:
            yield ":".join(keylist)
        else:
            yield from get_conditions_from_dict(v, keylist)
        keylist.pop()


def get_conditions_from_settings(root, keylist=[]):
    """Yield condition paths from SETTINGS leaves that contain a SAMPLES key."""
    if not isinstance(root, dict):
        return
    if "SAMPLES" in root and isinstance(root.get("SAMPLES"), list):
        yield ":".join(keylist)
        return
    for k, v in root.items():
        if not isinstance(v, dict):
            continue
        keylist.append(k)
        yield from get_conditions_from_settings(v, keylist)
        keylist.pop()


def _settings_leaf(condition):
    """SETTINGS node of condition 'A:B:C' without creating keys, {} if absent."""
    node = project.settingsDict
    for key in condition.split(":"):
        if not isinstance(node, dict) or key not in node:
            return {}
        node = node[key]
    return node if isinstance(node, dict) else {}


def get_table_conditions():
    """Proteomics conditions ('A:B:C'): selected in this session or declaring
    MASSSPEC in SETTINGS (samplesheet, config loaded for modification)."""
    conds = list(getattr(project, "tableConditions", None) or [])
    for cond in get_conditions_from_settings(project.settingsDict, []):
        if _settings_leaf(cond).get("MASSSPEC") and cond not in conds:
            conds.append(cond)
    return conds


def workflow_applies(workflow, maplist):
    """Table steps (DAP) run on proteomics conditions only, all other steps
    never on them."""
    is_table = ":".join(maplist) in get_table_conditions()
    return is_table == (workflow in table_workflows)


def _drop_path(root, path):
    """Delete root[path...] if present and remove parents it leaves empty."""
    nodes = [root]
    for key in path[:-1]:
        if not isinstance(nodes[-1], dict) or key not in nodes[-1]:
            return
        nodes.append(nodes[-1][key])
    if not isinstance(nodes[-1], dict) or path[-1] not in nodes[-1]:
        return
    del nodes[-1][path[-1]]
    for i in range(len(path) - 1, 0, -1):
        if isinstance(nodes[i], dict) and not nodes[i]:
            del nodes[i - 1][path[i - 1]]
        else:
            break


def prune_workflow_conditions(final_dict):
    """Remove condition entries a workflow does not apply to, e.g. MAPPING on a
    proteomics condition or DAP on a sequencing condition (adding conditions
    in modify mode creates them for every workflow)."""
    tables = get_table_conditions()
    if not tables:
        return
    conditions = set(get_conditions_from_dict(project.conditionsDict, []))
    conditions.update(get_conditions_from_settings(final_dict.get("SETTINGS", {}), []))
    for wf in list(project.workflowsDict.keys()):
        if not isinstance(final_dict.get(wf), dict):
            continue
        for cond in conditions:
            if not workflow_applies(wf, cond.split(":")):
                _drop_path(final_dict[wf], cond.split(":"))


def getPathesFromDict(d, value=None):
    def yield_func(d):
        q = [(d, [])]
        while q:
            n, p = q.pop(0)
            yield p
            if isinstance(n, dict):
                for k, v in n.items():
                    q.append((v, p + [k]))
            elif isinstance(n, list):
                for i, v in enumerate(n):
                    q.append((v, p + [i]))

    ret = [p for p in yield_func(d)]
    if value:
        sel = []
        for path in ret:
            if value in path:
                sel.append(path)
        return sel
    return ret


def decouple(d):
    string = json.dumps(d)
    return json.loads(string)


def print_dict_pointer(dict, path, copy, indent=6):
    text = json.dumps(dict, indent=indent)
    route = ["step"] + path.copy()
    out = f"\n{'='*60}\n\n"
    stepper = 1
    for line in text.split("\n"):
        level = int(((len(line) - len(line.lstrip(" "))) - indent) / indent)
        key = (
            line.replace('"', "")
            .replace("{", "")
            .replace("}", "")
            .replace(":", "")
            .replace(",", "")
            .strip()
        )
        if level + 1 >= len(route):
            out += line + "\n"
        elif not key:
            out += line + "\n"
        elif route[level + 1] == key and route[level] == "step":
            route[stepper] = "step"
            stepper += 1
            if len(route) == level + 2:
                if route[level - 1] == "step":
                    if copy and copy != [""]:
                        out += f"{line}    <=(add sub conditions here)\n"
                        option = f"enter ID's on condition level comma separated \n\nor copy {copy} with 'cp'"
                        guide.toclear += 2
                    else:
                        out += f"{line}    <=(add sub conditions here)\n"
                        option = "enter ID's on conditions comma separated "
                else:
                    out += f"{line}    <=(add sub conditions here)\n"
                    option = "enter ID's on conditions comma separated "
            else:
                out += line + "\n"
        else:
            out += line + "\n"
    out += f"\n{'='*60}\n\n"
    return out, option


def rec_tree_builder(subtree, leafes, path=[], tree=None, add_mode=False):
    if tree == None:
        tree = subtree
    if not leafes[0]:
        path.pop()
        return
    for leaf in leafes:
        if leaf not in subtree.keys():
            subtree[leaf] = NestedDefaultDict()
    copy = []
    for k, v in subtree.items():
        if str(v) == "{}":
            continue
        path.append(k)
        text, opt = print_dict_pointer(tree, path, copy)
        for line in text.split("\n"):
            if "<=(add sub conditions here)" in line:
                prYellow("  " + line)
            else:
                prRed("  " + line)
        guide.toclear += len(text.split("\n")) + 2
        guide.display(question=opt)
        guide.clear()
        if guide.answer != "":
            guide.answer = guide.answer.rstrip(",")
            leafes = [x for x in guide.answer.split(",")]
        elif guide.answer == "" and isinstance(v, dict) and v != {}:
            leafes = list(v.keys())
        else:
            leafes = [""]
        if leafes == ["cp"]:
            leafes = copy
        rec_tree_builder(subtree[k], leafes, path, tree, add_mode)
        copy = leafes
        leafes = [""]
    if len(path) > 0:
        path.pop()
    return


def depth(d):
    if isinstance(d, dict):
        return 1 + (max(map(depth, d.values())) if d else 0)
    return 0


def select_id_to_set(cdict, i, indent=6):
    text = json.dumps(cdict, indent=indent)
    project.settingsList = []
    d = depth(cdict)
    path = []
    reminder = ""
    counter = 0
    prRed(f"\n{'='*60}\n")
    for line in text.split("\n"):
        level = int(((len(line) - len(line.lstrip(" "))) - indent) / indent)
        key = (
            line.replace('"', "")
            .replace("{", "")
            .replace("}", "")
            .replace(":", "")
            .replace(",", "")
            .strip()
        )
        if key:
            if len(path) > level:
                path = path[: -(len(path) - level)]
            path.append(key)
        if level == i and ":" in line:
            if reminder != key:
                counter += 1
                reminder = key
                project.settingsList.append([])
        elif level < i and "{}" in line:
            counter += 1
            project.settingsList.append([])
        if "{}" in line:
            if "," in line:
                out = f"{line}{' '*(14-len(key) + indent*(d-2)-indent*level)} <={' '*((counter+1)%2)*2}  {counter}"
                if counter % 2:
                    prPurple("  " + out)
                else:
                    prLightPurple("  " + out)
            else:
                out = f"{line}{' '*(15-len(key) + indent*(d-2)-indent*level)} <={' '*((counter+1)%2)*2}  {counter}"
                if counter % 2:
                    prPurple("  " + out)
                else:
                    prLightPurple("  " + out)
            project.settingsList[-1].append(path)
        else:
            prRed("  " + line)
        guide.toclear += 1
    prRed(f"\n{'='*60}\n")
    guide.toclear += 6


def location(dictionary, setting, indent=6):
    prRed(f"\n{'='*60}\n")
    spots = copy.deepcopy(setting)
    d = depth(dictionary)
    text = json.dumps(dictionary, indent=indent)
    for line in text.split("\n"):
        switch = True
        level = int(((len(line) - len(line.lstrip(" "))) - indent) / indent)
        key = (
            line.replace('"', "")
            .replace("{", "")
            .replace("}", "")
            .replace(":", "")
            .replace(",", "")
            .strip()
        )
        if key:
            for path in spots:
                if not path:
                    continue
                if path[0] == key:
                    path.pop(0)
                    if not path:
                        if "," in line:
                            prYellow(
                                f"  {line}{' '*(14-len(key) + indent*(d-2)-indent*level)} <="
                            )
                        else:
                            prYellow(
                                f"  {line}{' '*(15-len(key) + indent*(d-2)-indent*level)} <="
                            )
                        switch = False
        if switch:
            prRed("  " + line)
        guide.toclear += 1
    prRed(f"\n{'='*60}\n")
    guide.toclear += 4


def pickle_unfinished(current_func):
    project.current_func = current_func
    file = os.path.join(
        current_path,
        "unfinished_config.pkl",
    )
    with open(file, "wb") as f:
        pickle.dump(project, f)


def show_settings():
    if guide.testing == False:
        return
    provars = NestedDefaultDict()
    provars["project.mode"] = project.mode
    provars["project.name"] = project.name
    provars["project.current_func"] = project.current_func
    provars["project.current_wf"] = project.current_wf
    provars["project.finished_settings"] = project.finished_settings
    provars["project.finished_maplists"] = project.finished_maplists
    provars["project.finished_set_keys"] = project.finished_set_keys
    provars["project.finished_set_maplists"] = project.finished_set_maplists
    provars["project.cores"] = project.cores
    provars["project.baseDict"] = project.baseDict
    provars["project.conditionsDict"] = project.conditionsDict
    provars["project.samplesDict"] = project.samplesDict
    provars["project.settingsDict"] = project.settingsDict
    provars["project.settingsList"] = project.settingsList
    provars["project.workflowsDict"] = project.workflowsDict
    provars["project.commentsDict"] = project.commentsDict
    print("============COPYME:\n")
    for name, var in provars.items():
        if isinstance(var, str):
            var = f"'{var}'"
        if isinstance(var, dict):
            var = json.dumps(var, indent=4)
        try:
            print(f"{name} = {var}")
        except Exception:
            print(f"{name} = NestedDefaultDict()")
    print("\n============")


def rlinput(prompt, prefill=""):
    readline.set_startup_hook(lambda: readline.insert_text(prefill))
    try:
        return input(prompt)
    finally:
        readline.set_startup_hook()


def complete(text, state):
    return (glob.glob(text + "*") + [None])[state]


def print_intro():
    print("version: " + __version__)
    print("https://MONSDA.readthedocs.io/en/latest/index.html\n")
    print(
        bold_color.BOLD
        + "M O N S D A   C O N F I G U R A T O R"
        + bold_color.END
        + "\n"
    )


readline.set_completer_delims(" \t\n;")
readline.parse_and_bind("tab: menu-complete")
readline.set_completer(complete)


################################################################################################################
####                                            CONVERSATION                                                ####
################################################################################################################


def prepare_project(template, config):
    # add template dict to project object
    project.baseDict = template
    # add comments to commentsdict and remove them from baseDict
    comment_pathes = getPathesFromDict(project.baseDict, "comment")
    for path in comment_pathes:
        if path[-1] != "comment":
            continue
        opt = get_by_path(project.baseDict, path)
        set_by_path(project.commentsDict, path, opt)
        del_by_path(project.baseDict, path)
    show_settings()
    return intro(config)


def intro(config):
    print_intro()
    if config:
        project.mode = "modify"
        return modify(config)
    opts = {
        "1": "create project",
        "2": "create config",
        "3": "modify config",
    }
    if os.path.exists(os.path.join(current_path, "unfinished_config.pkl")):
        opts["4"] = "continue unfinished"
    guide.display(
        question="choose an option",
        options=opts,
        proof=opts.keys(),
    )
    guide.clear(3)
    if guide.answer == "1":
        project.mode = "project"
        return new_project()
    if guide.answer == "2":
        project.mode = "config"
        return new_config()
    if guide.answer == "3":
        project.mode = "modify"
        return modify()
    if guide.answer == "4":
        project.unfinished_config = os.path.join(current_path, "unfinished_config.pkl")
        return continue_unfinished()


def continue_unfinished():
    global project
    file = project.unfinished_config
    with open(project.unfinished_config, "rb") as f:
        project = pickle.load(f)
    project.unfinished_config = file
    prGreen("\nCONTINUE WITH SETTINGS FROM")
    prCyan("\n   " + project.unfinished_config)
    prRed("\n   Condition-Tree:\n")
    print_dict(project.conditionsDict, gap="      ")
    prRed("\n   Workflows:\n")
    print_dict(project.workflowsDict, gap="      ")
    prRed("\n   Settings:\n")
    print_dict(project.settingsDict, gap="      ")
    globals()[project.current_func]()


def new_config():
    # pickle_unfinished("new_config")
    prGreen("\nCREATE NEW CONFIG")
    print("\n   Name:")
    guide.display(
        question="Enter the Name of the new config file",
        proof=None,
    )
    project.name = guide.answer
    project.path = current_path
    guide.clear(4)
    prCyan(f"   Name: config_{project.name}.json")
    show_settings()
    return add_workflows()


def new_project():
    # pickle_unfinished("new_project")
    prGreen("\nCREATE NEW PROJECT")
    print("\n   Directory:")
    existing = False
    er = 0
    while True:
        if er == 0:
            ques = "Enter the absolute path where your project-folder should be created"
        if er == 1:
            ques = "couldn't find this directory"
        guide.display(question=ques, spec=current_path)
        project.name = os.path.basename(guide.answer)
        project.path = guide.answer
        if os.path.isdir(project.path) and not existing:
            guide.clear(3)
            print("")
            guide.display(
                question="WARNING: Directory already exist.",
                options={
                    "1": "enter new path",
                    "2": "add another config file to existing folder",
                },
                proof=["1", "2"],
            )
            if guide.answer == "1":
                guide.clear(6)
                continue
            if guide.answer == "2":
                guide.clear(3)
                existing = True
        if os.path.isdir(project.path) and existing:
            guide.clear(4)
            prCyan(f"   Directory: {project.path}")
            print("\n   Subname: ")
            guide.display(question=f"enter subname to differ from '{project.name}'")
            project.subname = guide.answer
            guide.clear(4)
            prCyan(f"   Subname: {project.subname}")
            break
        if os.path.isdir(os.path.dirname(project.path)):
            guide.clear(4)
            prCyan(f"   Directory: {project.path}")
            break
        else:
            guide.clear(3)
            er = 1
    show_settings()
    return add_workflows()


def add_workflows(existing_workflows=None):
    pickle_unfinished("add_workflows")
    prGreen("\nADD WORKFLOWS\n")
    possible_workflows = list(project.baseDict.keys())
    for e in none_workflow_keys:
        if e in possible_workflows:
            possible_workflows.remove(e)
    if existing_workflows:
        for e in existing_workflows:
            if e in possible_workflows:
                possible_workflows.remove(e)
    posWorkDict = NestedDefaultDict()
    counter = 1
    for w in possible_workflows:
        posWorkDict[counter] = w
        counter += 1
    guide.display(
        question="choose WORKFLOWS comma separated",
        options=posWorkDict,
        proof=list(str(i) for i in posWorkDict.keys()),
    )
    addedW = []
    for number in guide.answer.split(","):
        wf = posWorkDict[int(number)]
        addedW.append(wf)
        project.workflowsDict[wf]
    guide.clear(3)
    prCyan(f"\n   Added Workflows: {', '.join(addedW)}")
    show_settings()
    if project.mode == "modify":
        return select_conditioning()
    if project.mode == "project" or "config":
        return create_condition_tree()


def create_condition_tree():
    pickle_unfinished("create_condition_tree")
    prGreen("\nCREATE CONDITION-TREE:")
    while True:
        rec_tree_builder(project.conditionsDict, [project.name])
        print("")
        print_dict(project.conditionsDict, gap="   ")
        guide.display(
            question="press enter to continue or type 'no' to create it again",
            proof=["", "no"],
        )
        if guide.answer == "no":
            guide.toclear += 2
            guide.clear()
            project.conditionsDict = NestedDefaultDict()
        else:
            guide.toclear += 2
            guide.clear()
            # prCyan("   Condition-Tree:\n")
            print_dict(project.conditionsDict, col="Cyan", gap="         ")
            project.settingsDict = decouple(project.conditionsDict)
            break
    show_settings()
    return add_sample_dirs()


def _parse_numbers(answer, valid):
    """'1,3-5' -> ['1', '3', '4', '5'], only numbers in valid."""
    out = []
    for part in [x for x in answer.split(",") if x]:
        if "-" in part:
            s, e = part.split("-", 1)
            if s.isdigit() and e.isdigit():
                out.extend(str(i) for i in range(int(s), int(e) + 1))
        else:
            out.append(part)
    return [x for x in out if x in valid]


def select_table_conditions(conditions):
    """Mark which of these conditions hold proteomics tables (DAP) instead of
    FASTQ. Asked only when a table workflow is selected next to FASTQ based
    ones; with table workflows only, every condition is a proteomics one."""
    wfs = set(project.workflowsDict.keys())
    if not wfs & set(table_workflows) or not conditions:
        return
    names = [":".join(c) for c in conditions]
    if wfs <= set(table_workflows):
        chosen = names
    else:
        prGreen("\nPROTEOMICS CONDITIONS")
        opts = {str(i + 1): n for i, n in enumerate(names)}
        while True:
            guide.display(
                question="enter the numbers of the proteomics conditions comma separated (DAP: quantified tables, no FASTQ; the others are sequencing conditions)",
                options=opts,
                proof=list(opts.keys()),
            )
            chosen = [opts[x] for x in _parse_numbers(guide.answer, opts)]
            if chosen:
                break
        guide.clear(len(opts) + 3)
    existing = list(getattr(project, "tableConditions", None) or [])
    project.tableConditions = existing + [n for n in chosen if n not in existing]
    prCyan(f"   Proteomics conditions: {', '.join(chosen)}")


def add_sample_dirs(only_conditions=None):
    pickle_unfinished("add_sample_dirs")
    # project.current_func_arg = only_conditions
    if args.samplesheet and only_conditions is None and project.mode in ["project", "config"]:
        return assign_samplesheet()
    conds = (
        only_conditions
        if only_conditions is not None
        else [p.split(":") for p in get_conditions_from_dict(project.conditionsDict, [])]
    )
    select_table_conditions(conds)
    tables = get_table_conditions()
    if conds and all(":".join(c) in tables for c in conds):
        # only proteomics conditions: no FASTQ, channels are set in set_settings
        if project.mode in ["project", "config"]:
            project.settingsDict = decouple(project.conditionsDict)
        show_settings()
        return set_settings()
    if "FETCH" in project.workflowsDict.keys():
        return assign_SRA(only_conditions)
    print("\n  FASTQ files:")
    path_to_samples_dict = NestedDefaultDict()
    er = 0
    while True:
        if er == 0:
            ques = "Enter an absolute path where samples are stored"
            sp = current_path
        if er == 3:
            ques = "Add another path or press enter to continue"
            sp = ""
        if er == 1:
            ques = f"Sorry, couldn't find '{dir}'. Enter an absolute path where samples are stored"
            sp = dir
        if er == 2:
            ques = "Samples must be specified to continue. Enter an absolute path where samples are stored"
            sp = current_path
        guide.display(
            question=ques,
            spec=sp,
        )
        dir = guide.answer
        if guide.answer == "" and len(project.samplesDict) == 0:
            er = 2
            guide.clear(3)
            continue
        if guide.answer == "" and len(project.samplesDict) != 0:
            guide.clear(3)
            break
        if not os.path.isdir(dir):
            er = 1
            guide.clear(3)
            continue
        if "dirpath" not in locals():
            guide.clear(4)
            prCyan("  FASTQ files:\n")
        else:
            guide.clear(3)
        print(f"         {dir}\n")
        opts = {"1": "single", "2": "paired", "3": "singlecell"}
        # print('\n')
        guide.display(
            question="Specify sequencing method", options=opts, proof=opts.keys()
        )
        seq = opts[guide.answer]
        print("")

        opts = {"1": "unstranded", "2": "rf", "3": "fr", "4": "ff"}
        guide.display(question="Specify strandedness", options=opts, proof=opts.keys())
        stranded = opts[guide.answer]

        if os.path.isdir(dir):
            counter = 0
            for dirpath, dirnames, filenames in os.walk(dir):
                for filename in [f for f in filenames if f.endswith(".fastq.gz")]:
                    counter += 1
                    name = filename.replace(".fastq.gz", "")
                    if seq == "paired":
                        if "_R1" in filename:
                            name = name.replace("_R1", "")
                        elif "_R2" in filename:
                            name = name.replace("_R2", "")
                        else:
                            prPurple(
                                f"{filename} does not follow naming convention. Please make sure all files have _R1 or respectively _R2 in their name."
                            )
                    project.samplesDict[name] = {
                        "file": filename,
                        "dir": dirpath,
                        "seq": seq,
                        "strand": stranded,
                        "cond": "",
                    }

            path_to_samples_dict[dir] = f"{counter} {seq} files found"
            guide.clear(14)
            prCyan(f"         {dir}  >  {counter} {seq} files found")
            # print_dict(project.samplesDict)
            er = 3
            continue
    counter = 1
    show_settings()
    return assign_samples(only_conditions)


def assign_samplesheet():
    pickle_unfinished("assign_samplesheet")
    prCyan("\n  Sample Assignment: samplesheet\n")

    samplesheet = str(args.samplesheet)
    if not os.path.isfile(samplesheet):
        prRed(f"Could not find samplesheet file: {samplesheet}")
        exit(1)

    cwd = os.getcwd()
    try:
        # Params initializes logging at import time via Utils.setup_logger and expects
        # a writable LOGS/ directory in the current working directory.
        os.makedirs(os.path.join(current_path, "LOGS"), exist_ok=True)
        os.chdir(current_path)
        from .Params import samplesheet_to_settings

        sheet_settings = samplesheet_to_settings(samplesheet)
    except Exception as e:
        prRed(f"Failed to parse samplesheet '{samplesheet}': {e}")
        exit(1)
    finally:
        os.chdir(cwd)

    if not sheet_settings:
        prRed(f"Samplesheet '{samplesheet}' did not produce SETTINGS entries")
        exit(1)

    project.settingsDict = decouple(sheet_settings)
    project.conditionsDict = NestedDefaultDict()
    project.samplesDict = NestedDefaultDict()

    condition_paths = [
        x.split(":") for x in get_conditions_from_settings(project.settingsDict)
    ]
    if not condition_paths:
        prRed(
            "No condition leaves with SAMPLES found in parsed samplesheet SETTINGS"
        )
        exit(1)

    for path in condition_paths:
        setInDict(project.conditionsDict, path, {})

    prGreen("Loaded condition tree and SETTINGS from samplesheet:")
    print_dict(project.conditionsDict, gap="      ")
    print("")
    print_dict(project.settingsDict, gap="      ")
    show_settings()
    return select_conditioning()


def assign_SRA(only_conditions=None):
    pickle_unfinished("assign_SRA")
    prCyan("\n  Sample Assignment:  SRA Accession Numbers\n")
    print(project.mode)
    if project.mode == "modify":
        safety_dict = decouple(project.settingsDict)
    if project.mode == "project" or project.mode == "config":
        safety_dict = decouple(project.conditionsDict)
        project.settingsDict = decouple(project.conditionsDict)
    if only_conditions:
        conditions = [":".join(x) for x in only_conditions]
    else:
        conditions = [
            pattern for pattern in get_conditions_from_dict(project.conditionsDict)
        ]
    guide.toclear = 0
    while True:
        for condition in conditions:
            if (
                "SAMPLES"
                in get_by_path(project.settingsDict, condition.split(":")).keys()
                or condition in get_table_conditions()
            ):
                continue

            ques = "Enter SRA Accession Numbers according to the displayed condition comma separated"
            cond_as_list = [x for x in condition.split(":")]
            location(project.settingsDict, [cond_as_list])
            guide.display(
                question=ques,
            )
            AccNumbers = guide.answer.split(",")

            opts = {"1": "single", "2": "paired", "3": "singlecell"}
            guide.display(
                question="Specify sequencing method", options=opts, proof=opts.keys()
            )
            seq = opts[guide.answer]

            opts = {"1": "unstranded", "2": "rf", "3": "fr", "4": "ff"}
            guide.display(
                question="Specify strandedness", options=opts, proof=opts.keys()
            )
            stranded = opts[guide.answer]
            project.sequencingDict[condition] = {"seq": seq, "strand": stranded}

            set_by_path(
                project.settingsDict,
                cond_as_list,
                {"SAMPLES": AccNumbers},
            )
            guide.clear(guide.toclear + 4)
        print_dict(project.settingsDict, gap="   ")
        guide.display(
            question="press enter to continue or type 'no' to assign samples again"
        )
        if guide.answer == "no":
            guide.toclear += 2
            project.settingsDict = decouple(safety_dict)
        else:
            guide.toclear += 2
            guide.clear()
            print_dict(project.settingsDict, col="Cyan", gap="         ")
            break
    show_settings()
    return set_settings()


def assign_samples(only_conditions=None):
    pickle_unfinished("assign_samples")
    prCyan("\n  Sample Assignment:\n")
    if only_conditions != None:
        conditions = [":".join(x) for x in only_conditions]
    else:
        conditions = [
            pattern for pattern in get_conditions_from_dict(project.conditionsDict)
        ]
    if project.mode == "modify":
        safety_dict = decouple(project.settingsDict)
    if project.mode == "project" or project.mode == "config":
        safety_dict = decouple(project.conditionsDict)
        project.settingsDict = decouple(project.conditionsDict)
    er = 0
    guide.toclear = 0
    while True:
        opts = NestedDefaultDict()
        number = 1
        space = 0
        for k in project.samplesDict.keys():
            if len(k) >= space:
                space = len(k)
        if er == 0:
            for k in project.samplesDict.keys():
                opts[
                    number
                ] = f"{k}{' '*(space+2-len(k))} in  {project.samplesDict[k]['dir']}"
                number += 1
        for condition in conditions:
            if (
                "SAMPLES"
                in get_by_path(project.settingsDict, condition.split(":")).keys()
                or condition in get_table_conditions()
            ):
                continue
            if er == 0:
                ques = "enter all sample-numbers according to the displayed condition comma separated or * to select all or define a range - separated"
            if er == 1:
                guide.clear(guide.toclear + 4)
                ques = "ERROR: Its not possible to merge single-end and paired-end samples, try again"

            cond_as_list = [x for x in condition.split(":")]
            location(project.settingsDict, [cond_as_list])

            guide.display(
                question=ques, options=opts, proof=[str(i) for i in opts.keys()] + ["*"]
            )

            check_seq = set()
            if guide.answer == "*":
                for num in [str(i) for i in opts.keys()]:
                    check_seq.add(
                        project.samplesDict[opts[int(num)].split(" ")[0]]["seq"]
                    )
            else:
                for num in guide.answer.split(","):
                    if "-" in num:
                        s, e = map(int, num.split("-"))
                        for i in range(s, e + 1):
                            check_seq.add(
                                project.samplesDict[opts[int(i)].split(" ")[0]]["seq"]
                            )
                    else:
                        check_seq.add(
                            project.samplesDict[opts[int(num)].split(" ")[0]]["seq"]
                        )
            if len(check_seq) > 1:
                er = 1
                break
            else:
                er = 0
            samplesInList = []
            if guide.answer == "*":
                for num in [str(i) for i in opts.keys()]:
                    project.samplesDict[opts[int(num)].split(" ")[0]][
                        "cond"
                    ] = condition
                    samplesInList.append(opts[int(num)].split(" ")[0])
            else:
                for num in guide.answer.split(","):
                    if "-" in num:
                        s, e = map(int, num.split("-"))
                        for i in range(s, e + 1):
                            project.samplesDict[opts[int(i)].split(" ")[0]][
                                "cond"
                            ] = condition
                            samplesInList.append(opts[int(i)].split(" ")[0])
                    else:
                        project.samplesDict[opts[int(num)].split(" ")[0]][
                            "cond"
                        ] = condition
                        samplesInList.append(opts[int(num)].split(" ")[0])
            set_by_path(
                project.settingsDict,
                cond_as_list,
                {"SAMPLES": samplesInList},
            )
            guide.clear(guide.toclear + 4)
        if er == 1:
            continue
        print_dict(project.settingsDict, gap="   ")
        guide.display(
            question="press enter to continue or type 'no' to assign samples again"
        )
        if guide.answer == "no":
            guide.toclear += 2
            project.settingsDict = decouple(safety_dict)
        else:
            guide.toclear += 2
            guide.clear()
            print_dict(project.settingsDict, col="Cyan", gap="         ")
            break
    show_settings()
    return set_settings()


def _settings_leaf_for_write(maplist):
    node = project.settingsDict
    for key in maplist:
        if not isinstance(node.get(key), dict):
            node[key] = {}
        node = node[key]
    return node


def set_table_settings(maplist):
    """SETTINGS of a proteomics (DAP) condition: SAMPLES are channel ids,
    MASSSPEC replaces SEQUENCING, GROUPS (required) and BATCHES (plex). No
    reference or annotation; values given by a samplesheet are kept."""
    comments = project.commentsDict["SETTINGS"]["comment"]
    leaf = _settings_leaf_for_write(maplist)
    leaf.pop("SEQUENCING", None)
    prPurple("   proteomics condition (DAP): quantified tables, no FASTQ\n")

    samples = [str(x) for x in (leaf.get("SAMPLES") or [])]
    while not samples:
        print("   SAMPLES (TMT channel ids):")
        guide.display(question=comments["SAMPLES"])
        answer = [x for x in guide.answer.split(",") if x]
        if answer and len(set(answer)) == len(answer):
            samples = answer
        else:
            prRed("   channel ids are required and must be unique")
    leaf["SAMPLES"] = samples
    guide.clear(4)
    prCyan(f"   SAMPLES: {', '.join(samples)}")

    massspec = str(leaf.get("MASSSPEC") or "")
    if not massspec:
        if len(massspec_chemistries) == 1:
            massspec = massspec_chemistries[0]
        else:
            opts = {str(i + 1): c for i, c in enumerate(massspec_chemistries)}
            print("   MASSSPEC:")
            guide.display(question=comments["MASSSPEC"], options=opts, proof=list(opts))
            massspec = opts[guide.answer]
            guide.clear(len(opts) + 4)
    leaf["MASSSPEC"] = massspec
    prCyan(f"   MASSSPEC: {massspec}")

    for key, required in (("GROUPS", True), ("BATCHES", False)):
        values = [str(x) for x in (leaf.get(key) or [])]
        if len(values) == len(samples) and all(values):
            prCyan(f"   {key}: {', '.join(values)}")
            continue
        while True:
            print(f"   {key}:")
            guide.display(
                question=f"{comments[key]} ({len(samples)} channels: {', '.join(samples)})"
            )
            values = [x for x in guide.answer.split(",")] if guide.answer else []
            if len(values) == len(samples) and all(values):
                break
            if not values and not required:
                break
            prRed(f"   {key} needs one entry per channel ({len(samples)})")
        guide.clear(4)
        if values:
            leaf[key] = values
        else:
            leaf.pop(key, None)
        prCyan(f"   {key}: {', '.join(values) if values else '-'}")


def set_settings():
    pickle_unfinished("set_settings")
    prGreen("\nGENERAL SETTINGS")
    print("(blank entry possible)")
    guide.toclear = 0
    safety_dict = decouple(project.settingsDict)
    conditions_list = [
        pattern.split(":")
        for pattern in get_conditions_from_dict(project.conditionsDict)
    ]
    while True:
        previous_maplist = []
        for maplist in conditions_list:
            if maplist in project.finished_set_maplists:
                continue
            prRed(f"\n   Condition:   {' : '.join(maplist)} \n")
            if ":".join(maplist) in get_table_conditions():
                set_table_settings(maplist)
                project.finished_set_maplists.append(maplist)
                continue
            seq = ""
            strand = ""
            for k in project.samplesDict.keys():
                try:
                    if project.samplesDict[k]["cond"] == ":".join(maplist):
                        seq = project.samplesDict[k]["seq"]
                        strand = project.samplesDict[k]["strand"]
                except (KeyError, TypeError):
                    continue
            if not seq:
                # SRA accessions don't populate samplesDict, look up the
                # seq/strand recorded for this condition by assign_SRA instead.
                sra_info = project.sequencingDict.get(":".join(maplist))
                if sra_info:
                    seq = sra_info.get("seq", "")
                    strand = sra_info.get("strand", "")
            sequencing = f"{seq},{strand}" if strand else seq
            setInDict(project.settingsDict, maplist + ["SEQUENCING"], sequencing)
            settings_to_make = ["REFERENCE", "DECOY", "GTF", "GFF"]
            if list(set(project.workflowsDict.keys()) & set(IP_workflows)):
                settings_to_make = settings_to_make + ["IP"]
            if list(set(project.workflowsDict.keys()) & set(comparable_workflows)):
                settings_to_make = settings_to_make + ["GROUPS", "TYPES", "BATCHES"]
            if list(set(project.workflowsDict.keys()) & set(index_prefix_workflows)):
                settings_to_make = settings_to_make + ["INDEX", "PREFIX"]
            last_answer = current_path
            for key in settings_to_make:
                if key in project.finished_set_keys:
                    continue
                print(f"   {key}:")
                if key in ["REFERENCE", "DECOY", "GTF", "GFF", "IP"]:
                    if previous_maplist:
                        if key in ["GTF", "GFF"]:
                            s = get_by_path(
                                project.settingsDict,
                                previous_maplist + ["ANNOTATION", key],
                            )
                        else:
                            s = get_by_path(
                                project.settingsDict, previous_maplist + [key]
                            )
                    else:
                        s = last_answer
                    if key in ["GTF", "GFF"]:
                        suffix = f".{key.lower()}"
                        p = f"end_exist_{suffix}|{suffix}.gz|{suffix}.bgz"
                    elif key == "REFERENCE":
                        p = "end_exist_.fa|.fa.gz|.fa.bgz"
                    elif key == "IP":
                        p = None
                    else:
                        p = "end_exist_.fa.gz"
                else:
                    p = None
                    s = None
                guide.display(
                    question=f"{project.commentsDict['SETTINGS']['comment'][key]}",
                    spec=s,
                    proof=p,
                )
                guide.clear(4)
                last_answer = guide.answer
                prCyan(f"   {key}: {guide.answer}")
                if key in ["GTF", "GFF"]:
                    setInDict(
                        project.settingsDict,
                        maplist + ["ANNOTATION", key],
                        guide.answer,
                    )
                elif key in ["GROUPS", "TYPES", "BATCHES"] and guide.answer:
                    setInDict(
                        project.settingsDict, maplist + [key], guide.answer.split(",")
                    )
                else:
                    setInDict(project.settingsDict, maplist + [key], guide.answer)
                project.finished_set_keys.append(key)
            previous_maplist = maplist
            project.finished_set_keys = []
            project.finished_set_maplists.append(maplist)
        guide.toclear = 0
        print("\n\n   SETTINGS Key:\n")
        print_dict(project.settingsDict, gap="   ")
        guide.display(
            question="\npress enter to continue or type 'no' to make settings again",
            proof=["", "no"],
        )
        if guide.answer == "":
            guide.toclear += 7
            guide.clear()
            prCyan("\n\n   SETTINGS Key:\n")
            print_dict(project.settingsDict, col="Cyan", gap="         ")
            show_settings()
            if project.mode == "project" or project.mode == "config":
                return select_conditioning()
            if project.mode == "modify":
                return fillup_workflows()
        if guide.answer == "no":
            project.settingsDict = decouple(safety_dict)
            continue


def modify(config=None):
    # pickle_unfinished("modify")
    prGreen("\nMODIFY PROJECT")
    er = 0
    while True:
        if er == 0:
            ques = "Enter the absolute path of the config file to be modified"
        if er == 1:
            ques = "couldn't find the file"
            config = None
        if er == 2:
            ques = (
                "can't read the file, check if it's the right file or if it's corrupted"
            )
        if not config:
            guide.display(question=ques, spec=current_path)
            config = guide.answer
        if not os.path.isfile(config):
            guide.clear(3)
            er = 1
            continue
        try:
            modify_config = load_configfile(config)
            project.path = os.path.dirname(config)
            project.name = list(modify_config["SETTINGS"].keys())[0]
            project.cores = modify_config["MAXTHREADS"]
            project.settingsDict = modify_config["SETTINGS"]
            project.conditionsDict = NestedDefaultDict()

            if not config:
                guide.clear(2)
            else:
                print("")
            prCyan(f"   {config}")
        except Exception:
            er = 2

        condition_pathes = getPathesFromDict(modify_config, "SAMPLES")
        for path in condition_pathes:
            if path[-1] == "SAMPLES":
                path = path[1:-1]
                setInDict(project.conditionsDict, path, {})
        project.finished_set_maplists = [
            pattern.split(":")
            for pattern in get_conditions_from_dict(project.conditionsDict)
        ]
        active_workflows = modify_config["WORKFLOWS"].split(",")
        inactive_workflows = list(modify_config.keys())
        for e in none_workflow_keys:
            if e in inactive_workflows:
                inactive_workflows.remove(e)
        for wf in inactive_workflows:
            project.workflowsDict[wf] = decouple(modify_config[wf])
        for e in modify_config["WORKFLOWS"].split(","):
            if e in inactive_workflows:
                inactive_workflows.remove(e)
        de_conf = modify_config.get("DE")
        project.postde = (
            de_conf.get("POSTDE", {"enabled": False})
            if isinstance(de_conf, dict)
            else {"enabled": False}
        )
        if "DE" in project.workflowsDict:
            project.workflowsDict["DE"].pop("POSTDE", None)
        prRed("\n   Following configuration was found :\n")
        prRed("   Condition-Tree:\n")
        print_dict(project.conditionsDict, gap="      ")
        prRed("\n   active WORKFLOWS:\n")
        if active_workflows:
            print("      " + ", ".join(active_workflows))
        else:
            print("      -")
        prRed("\n   inactive WORKFLOWS:\n")
        if inactive_workflows:
            print("      " + ", ".join(inactive_workflows))
        else:
            print("      -")

        print("\nWhat do you want to do...\n")
        opts = NestedDefaultDict()
        opts["1"] = "add workflows"
        opts["2"] = "remove workflows"
        opts["3"] = "add conditions"
        opts["4"] = "remove conditions"
        opts["5"] = "configure PostDE"
        opts["6"] = "choose another file"
        guide.display(question="choose an option", options=opts, proof=opts.keys())
        guide.clear(3)
        if guide.answer == "1":
            return add_workflows(inactive_workflows + active_workflows)
        if guide.answer == "2":
            return remove_workflows(active_workflows, inactive_workflows)
        if guide.answer == "3":
            return add_conditions()
        if guide.answer == "4":
            return remove_conditions()
        if guide.answer == "5":
            return finalize()
        if guide.answer == "6":
            project.settingsDict = NestedDefaultDict()
            project.conditionsDict = NestedDefaultDict()
            project.workflowsDict = NestedDefaultDict()
            continue


def add_conditions():
    pickle_unfinished("add_conditions")
    prGreen("\n\nADD CONDIIONS")
    old_conditions = [
        pattern.split(":")
        for pattern in get_conditions_from_dict(project.conditionsDict)
    ]
    while True:
        new_conditions = decouple(project.conditionsDict)
        rec_tree_builder(new_conditions, [project.name], add_mode=True)
        print("\n   New Condition-Tree:\n")
        print_dict(new_conditions, gap="   ")
        guide.display(
            question="press enter to apply changes or type 'no' to make changes again",
            proof=["", "no"],
        )
        if guide.answer == "no":
            guide.toclear += 3
            guide.clear()
            continue
        else:
            project.conditionsDict = new_conditions
            guide.toclear += 4
            guide.clear()
            prCyan("   New Condition-Tree:\n")
            print_dict(project.conditionsDict, col="Cyan", gap="         ")
            # project.settingsDict = decouple(project.conditionsDict)
            break

    all_conditions = [
        pattern.split(":")
        for pattern in get_conditions_from_dict(project.conditionsDict)
    ]
    print(all_conditions)
    new_conditions = [x for x in all_conditions if x not in old_conditions]
    print(new_conditions)
    for condition in new_conditions:
        setInDict(project.settingsDict, condition, NestedDefaultDict())
        for wf in project.workflowsDict.keys():
            setInDict(project.workflowsDict, [wf] + condition, NestedDefaultDict())
    show_settings()
    return add_sample_dirs(new_conditions)


def remove_workflows(actives, inactives):
    pickle_unfinished("remove_workflows")
    prGreen("\n\nREMOVE WORKFLOWS")
    workflows = project.workflowsDict.keys()
    opts = NestedDefaultDict()
    number = 1
    for wf in workflows:
        opts[str(number)] = wf
        number += 1
    while True:
        print("\nfollowing workflows exist:\n")
        guide.display(
            question="enter numbers of workflows to be removed comma separated",
            options=opts,
            proof=opts.keys(),
        )
        new_workflows = decouple(project.workflowsDict)
        new_actives = copy.deepcopy(actives)
        new_inactives = copy.deepcopy(inactives)
        for key, value in opts.items():
            if key in guide.answer.split(","):
                new_workflows.pop(value)
                if value in new_actives:
                    new_actives.remove(value)
                if value in new_inactives:
                    new_inactives.remove(value)
        prRed("\n   active WORKFLOWS:\n")
        if new_actives:
            print("      " + ", ".join(new_actives))
        else:
            print("      -")
        prRed("\n   inactive WORKFLOWS:\n")
        if new_inactives:
            print("      " + ", ".join(new_inactives))
        else:
            print("      -")
        guide.display(
            question="press enter to apply changes or type 'no' to make changes again",
            proof=["", "no"],
        )
        if guide.answer == "":
            project.workflowsDict = new_workflows
            return finalize()
        if guide.answer == "no":
            continue


def remove_conditions():
    pickle_unfinished("remove_conditions")
    prGreen("\n\nREMOVE CONDITIONS")
    conditions = get_conditions_from_dict(project.conditionsDict)
    opts = NestedDefaultDict()
    number = 1
    for c in conditions:
        opts[str(number)] = c
        number += 1
    while True:
        new_settings = decouple(project.settingsDict)
        new_workflows = decouple(project.workflowsDict)
        new_conditions = decouple(project.conditionsDict)
        print("\nfollowing conditions exist:\n")
        guide.display(
            question="enter numbers of conditions to be removed comma separated",
            options=opts,
            proof=opts.keys(),
        )
        numbers = guide.answer.split(",")
        for number in numbers:
            path_to_remove = opts[number].split(":")
            del_by_path(new_settings, path_to_remove)
            del_by_path(new_conditions, path_to_remove)
            for key in new_workflows.keys():
                del_by_path(new_workflows, [key] + path_to_remove)
        prRed("\nNew condition-Tree:")
        print_dict(new_conditions)
        guide.display(
            question="press enter to apply changes or type 'no' to make changes again",
            proof=["", "no"],
        )
        if guide.answer == "":
            project.settingsDict = new_settings
            project.workflowsDict = new_workflows
            project.conditionsDict = new_conditions
            return finalize()
        if guide.answer == "no":
            continue


def select_conditioning():
    pickle_unfinished("select_conditioning")
    conditions = [
        pattern.split(":")
        for pattern in get_conditions_from_dict(project.conditionsDict)
    ]
    if len(conditions) == 1:
        project.settingsList = [conditions]
        return set_workflows()
    prGreen("\n\nSELECT CONDITIONS")
    guide.toclear = 0
    while True:
        d = depth(project.conditionsDict)
        for i in range(d - 1):
            select_id_to_set(project.conditionsDict, i)
            print(
                "In the following steps you will make different settings for each condition.\nTo avoid repetitions, specify which conditions should get the same settings\nYou will set all conditions with the same number at once afterwards"
            )
            guide.display(
                question="To loop through the possible selections press enter\n Type 'ok' to accept your settings",
                proof=["ok", ""],
            )
            guide.toclear += 6
            if guide.answer == "ok":
                guide.clear(8)
                show_settings()
                return set_workflows()
            else:
                guide.clear()


def fillup_workflows():
    pickle_unfinished("fillup_workflows")
    conditions = [
        pattern.split(":")
        for pattern in get_conditions_from_dict(project.conditionsDict)
    ]
    fillupDict = NestedDefaultDict()
    for wf in project.workflowsDict.keys():
        fillupDict[wf]["on"] = []
        fillupDict[wf]["off"] = []
        for condition in conditions:
            if not workflow_applies(wf, condition):
                continue  # proteomics vs sequencing conditions
            if not get_by_path(project.workflowsDict, [wf] + condition):
                fillupDict[wf]["off"].append(condition)
            if get_by_path(project.workflowsDict, [wf] + condition):
                fillupDict[wf]["on"].append(condition)

    for wf in project.workflowsDict.keys():
        for off_con in fillupDict[wf]["off"]:
            location(project.workflowsDict[wf], [off_con])
            prGreen(f"FILLUP WORKFLOW-SETTINGS FOR {wf}\n")
            opts = NestedDefaultDict()
            number = 1
            for on_con in fillupDict[wf]["on"]:
                opts[str(number)] = f"copy from {':'.join(on_con)}"
                number += 1
            opts[str(number)] = "make new settings"
            guide.display(question="enter option", options=opts, proof=opts.keys())
            if opts[guide.answer] == "make new settings":
                project.settingsList = [[off_con]]
                set_workflows(wf)
            else:
                copy_con = opts[guide.answer].split(" ")[-1].split(":")
                toadd = get_by_path(project.workflowsDict, [wf] + copy_con)
                setInDict(project.workflowsDict, [wf] + off_con, toadd)
    return finalize()


def _group_levels(setting):
    """GROUPS of these conditions in order of first appearance (DAP LEVELS)."""
    levels = []
    for maplist in setting:
        for g in _settings_leaf(":".join(maplist)).get("GROUPS") or []:
            if str(g) and str(g) not in levels:
                levels.append(str(g))
    return levels


def set_workflows(wf=None):
    pickle_unfinished("set_workflows")
    if wf:
        workflows = [wf]
    else:
        workflows = project.workflowsDict.keys()
    for workflow in workflows:
        if not project.workflowsDict[workflow] or wf or workflow == project.current_wf:
            project.current_wf = workflow
            prGreen(f"\nMAKE SETTINGS FOR {workflow}\n")
            opt_dict = NestedDefaultDict()
            tools_to_use = NestedDefaultDict()
            features_to_use = NestedDefaultDict()
            #
            if (
                "TOOLS" in project.baseDict[workflow].keys()
                and project.workflowsDict[workflow]["TOOLS"]
            ):
                tools_to_use = project.workflowsDict[workflow]["TOOLS"]
            if (
                "TOOLS" in project.baseDict[workflow].keys()
                and not project.workflowsDict[workflow]["TOOLS"]
            ):
                number = 1
                for k in project.baseDict[workflow]["TOOLS"].keys():
                    opt_dict[number] = k
                    number += 1
                if number > 2:
                    print("   Tools:\n")
                    guide.display(
                        question="Select from these available Tools comma separated:",
                        options=opt_dict,
                        proof=[str(i) for i in opt_dict.keys()],
                    )
                    guide.clear(len(opt_dict) + 5)
                    for number in guide.answer.split(","):
                        tools_to_use[opt_dict[int(number)]] = project.baseDict[
                            workflow
                        ]["TOOLS"][opt_dict[int(number)]]
                    prCyan(f"   Tools: {', '.join(tools_to_use.keys())}")
                else:
                    tools_to_use[opt_dict[int(1)]] = project.baseDict[workflow][
                        "TOOLS"
                    ][opt_dict[int(1)]]
                    prCyan(f"   Tool: {', '.join(tools_to_use.keys())}")

            if (
                "FEATURES" in project.baseDict[workflow].keys()
                and project.workflowsDict[workflow]["FEATURES"]
            ):
                features_to_use = project.workflowsDict[workflow]["FEATURES"]
            if (
                "FEATURES" in project.baseDict[workflow].keys()
                and not project.workflowsDict[workflow]["FEATURES"]
                and "countreads" in tools_to_use
            ):
                opt_dict = NestedDefaultDict()
                number = 1
                for k in project.baseDict[workflow]["FEATURES"].keys():
                    opt_dict[number] = k
                    number += 1
                if number > 2:
                    print("   FEATURES:\n")
                    guide.display(
                        question='Select from these available FEATURES comma separated. Defines FEATURES that are used to count as key and their identifiers in the corresponding annotation as value, e.g "gene":"gene_id". IFF other features than those preselected are needed or they do not map to the standard identifiers (gene_id for exon and gene, please change them manually after config was created.)',
                        options=opt_dict,
                        proof=[str(i) for i in opt_dict.keys()],
                    )
                    guide.clear(len(opt_dict) + 5)
                    for number in guide.answer.split(","):
                        features_to_use[opt_dict[int(number)]] = project.baseDict[
                            workflow
                        ]["FEATURES"][opt_dict[int(number)]]
                    prCyan(f"   FEATURES: {', '.join(features_to_use.keys())}")
                else:
                    features_to_use[opt_dict[int(1)]] = project.baseDict[workflow][
                        "FEATURES"
                    ][opt_dict[int(1)]]
                    prCyan(f"   FEATURE: {', '.join(features_to_use.keys())}")

            if (
                workflow == "PEAKS"
                and "macs" in ", ".join(tools_to_use.keys())
                or workflow in comparable_workflows + table_workflows
            ):
                prRed("\n   Settings for differential Analyses:\n")

            if "CUTOFFS" in project.baseDict[workflow].keys() and not wf:
                project.workflowsDict[workflow].update({"CUTOFFS": {}})
                project.workflowsDict[workflow]["CUTOFFS"].update(
                    project.baseDict[workflow]["CUTOFFS"]
                )

                for key, value in project.baseDict[workflow]["CUTOFFS"].items():
                    print(f"      {key}:")
                    guide.display(
                        question="set cutoff", proof="only_numbers", spec=value
                    )
                    guide.clear(4)
                    prCyan(f"      {key}: {guide.answer}")
                    set_by_path(
                        project.workflowsDict,
                        [workflow, "CUTOFFS", key],
                        str(guide.answer),
                    )

            if (
                workflow == "PEAKS"
                and "macs2" in ", ".join(tools_to_use.keys())
                or workflow in comparable_workflows + table_workflows
                and not project.workflowsDict[workflow]["COMPARABLE"]
            ):
                project.workflowsDict[workflow]["COMPARABLE"]
                if workflow not in table_workflows:
                    project.workflowsDict[workflow]["EXCLUDE"] = []
                prCyan("      Comparables:\n")
                if workflow in table_workflows:
                    print(
                        "      without contrasts OPTIONS.TEST decides (default all pairwise)\n"
                    )
                groups = set()
                conditions = get_conditions_from_dict(project.conditionsDict)
                for condition in conditions:
                    # only groups of the conditions this workflow runs on
                    if not workflow_applies(workflow, condition.split(":")):
                        continue
                    groups.update(
                        get_by_path(
                            project.settingsDict, condition.split(":") + ["GROUPS"]
                        )
                    )
                if len(groups) < 2:
                    guide.clear(2)
                    prCyan("      Comparables: No Groups found\n")
                    project.workflowsDict[workflow]["COMPARABLE"] = (
                        {} if workflow in table_workflows else ""
                    )
                else:
                    while True:
                        guide.display(
                            question="Press enter to add another differential contrast or type 'ok' to accept",
                            proof=["", "ok"],
                        )
                        if guide.answer == "ok":
                            guide.clear(2)
                            break

                        number = 1
                        guide.clear(2)
                        opt_dict = NestedDefaultDict()
                        for g in sorted(groups):
                            opt_dict[str(number)] = g
                            number += 1
                        contrast = [[], []]
                        guide.display(
                            question="select base-condition",
                            options=opt_dict,
                            proof=opt_dict.keys(),
                        )
                        guide.toclear += 2
                        contrast[0].append(opt_dict[guide.answer])
                        del opt_dict[guide.answer]
                        print("")
                        guide.display(
                            question="select contrast-condition",
                            options=opt_dict,
                            proof=opt_dict.keys(),
                        )
                        guide.toclear += 2
                        contrast[1].append(opt_dict[guide.answer])

                        guide.toclear += 2
                        guide.clear()
                        comp_name = "-VS-".join(x[0] for x in contrast)
                        prCyan(f"         {comp_name}")
                        project.workflowsDict[workflow]["COMPARABLE"][
                            comp_name
                        ] = contrast
                guide.clear(1)

            for setting in project.settingsList:
                # DAP only on proteomics conditions, the rest never on them
                setting = [m for m in setting if workflow_applies(workflow, m)]
                if not setting or setting in project.finished_settings:
                    continue
                prRed(
                    f"\n   Selected Conditions:   {' / '.join([':'.join(c) for c in setting])}"
                )
                for tool, bin in tools_to_use.items():
                    project.workflowsDict[workflow]["TOOLS"][tool] = bin
                    for maplist in setting:
                        if maplist in project.finished_maplists:
                            continue
                        setInDict(
                            project.workflowsDict,
                            [workflow] + maplist + [tool, "OPTIONS"],
                            {},
                        )

                    prPurple(f"\n      Set OPTIONS for tool:  {tool}\n")
                    for option in project.baseDict[workflow][tool]["OPTIONS"]:
                        print(f"      Option: '{option}'")
                        call = project.baseDict[workflow][tool]["OPTIONS"][option]
                        # structured options (DAP: lists, nested dicts) are
                        # edited as JSON
                        structured = not isinstance(call, str)
                        if workflow in table_workflows and option == "LEVELS" and not call:
                            call = _group_levels(setting)
                        spec = json.dumps(call) if structured else call
                        guide.toclear = 0
                        while True:
                            guide.display(
                                question=f"{project.commentsDict[workflow][tool]['comment'][option]}",
                                spec=spec,
                                whitespace=True,
                            )
                            optsDict = guide.answer
                            if not structured:
                                # DAP options are enums, empty keeps the default
                                if workflow in table_workflows and not optsDict.strip():
                                    optsDict = call
                                break
                            try:
                                optsDict = (
                                    json.loads(guide.answer)
                                    if guide.answer.strip()
                                    else call
                                )
                                break
                            except ValueError:
                                prRed("      not valid JSON, try again")
                                spec = guide.answer
                        for maplist in setting:
                            setInDict(
                                project.workflowsDict,
                                [workflow] + maplist + [tool, "OPTIONS", option],
                                copy.deepcopy(optsDict),
                            )
                        project.finished_maplists.append(maplist)
                        guide.clear(4)
                        prCyan(f"      {option}:  {guide.answer}")
                for feat, fid in features_to_use.items():
                    project.workflowsDict[workflow]["FEATURES"][feat] = fid
                project.finished_settings.append(setting)
                project.finished_maplists = []
            project.finished_settings = []
    show_settings()
    if project.mode == "project" or project.mode == "config":
        return set_cores()
    if project.mode == "modify":
        return finalize()


def set_cores():
    pickle_unfinished("set_cores")
    prGreen("\nSET THREADS\n")
    print("   MAXTHREADS:")
    guide.display(
        question="set the maximum number of cores that can be used",
        proof="only_numbers",
    )
    guide.clear(5)
    prCyan(f"\n   MAXTHREADS: {guide.answer}")
    project.cores = str(guide.answer)
    show_settings()
    return finalize()


def configure_postde(final_dict):
    workflows = [
        w.strip()
        for w in str(final_dict.get("WORKFLOWS", "")).split(",")
        if w.strip()
    ]
    if "DE" not in workflows:
        return
    current = getattr(project, "postde", {"enabled": False})
    guide.display(
        question="Enable PostDE analysis (GO/GSEA/GSVA/decoupleR/dream) after DE?",
        proof=["yes", "no"],
        spec="yes" if current.get("enabled") else "no",
    )
    if guide.answer.strip().lower() not in ("yes", "y"):
        final_dict["DE"]["POSTDE"] = {"enabled": False}
        return
    section = (
        current
        if current.get("enabled") and len(current) > 1
        else json.loads(json.dumps(POSTDE_DEFAULTS))
    )
    section["enabled"] = True
    final_dict["DE"]["POSTDE"] = section
    try:
        load_postde_config(final_dict)
    except ValueError as err:
        prRed("DE.POSTDE invalid, please edit it in the written config: " + str(err))
    prCyan(
        "   DE.POSTDE was added with default settings (gProfiler, hsapiens), edit the written config to adjust organism, methods and background."
    )


def finalize():
    pickle_unfinished("finalize")
    final_dict = NestedDefaultDict()

    final_dict["WORKFLOWS"] = ",".join(project.workflowsDict.keys())
    final_dict["BINS"] = ""  # project.baseDict["BINS"]
    final_dict["MAXTHREADS"] = project.cores
    final_dict["VERSION"] = __version__
    final_dict["SETTINGS"] = project.settingsDict
    final_dict.update(project.workflowsDict)
    prune_workflow_conditions(final_dict)
    if set(project.workflowsDict.keys()) & set(table_workflows) and not get_table_conditions():
        prRed(
            "   DAP needs proteomics conditions (MASSSPEC), add one via 'add conditions'"
        )
    configure_postde(final_dict)

    if project.subname:
        configfile = f"config_{'_'.join([project.name,project.subname])}.json"
    else:
        configfile = f"config_{project.name}.json"
    print("\n")
    prGreen("FINAL CONFIGURATION:\n")
    print_dict(final_dict)
    print("\n")

    if project.mode == "config":
        print("Above is your final configuration of MONSDA.")
        guide.display(
            question=f"\npress enter to create the config_{project.name}.json file or type 'abort' before it gets serious",
            proof=["", "abort"],
        )
    if project.mode == "project":
        space = len(configfile)
        print(
            "Above is your final configuration of MONSDA. The Guide will create this directory as new project:\n"
        )
        prGreen(f"  {os.path.dirname(project.path)}")
        prGreen(f"  └─{os.path.basename(project.path)}")
        prGreen(
            f"     ├─FASTQ{' '*(space-5)}   >  contains symlinks of your samplefiles"
        )
        prGreen(
            f"     ├─GENOMES{' '*(space-7)}   >  contains symlinks of your reference files"
        )
        prGreen(f"     └─{configfile}   >  your brand new configuration file")

        guide.display(
            question="\npress enter to create your project or type 'abort' before it gets serious",
            proof=["", "abort"],
        )
    if project.mode == "modify":
        print("Above is your updated configuration of MONSDA\n")
        print(
            "The old config-file will be preserved (it will have a timestamp in it's name)\n"
        )
        guide.display(
            question=f"\npress enter to update {configfile} or type 'abort' before it gets serious",
            proof=["", "abort"],
        )

    if guide.answer == "abort":
        quit()
    else:
        guide.clear(3)
        return create_project(final_dict)


def create_project(final_dict):
    if project.mode == "project":
        # create Project Folder
        cwd = os.getcwd()
        if not os.path.exists(project.path):
            os.mkdir(project.path)
        fastq = os.path.join(project.path, "FASTQ", project.name)
        gen = os.path.join(project.path, "GENOMES")
        if not os.path.exists(fastq):
            os.makedirs(fastq)
        if not os.path.exists(gen):
            os.makedirs(gen)

        # LINK samples into FASTQ and insert samplenames in dict
        for k in project.samplesDict.keys():
            if project.samplesDict[k]["cond"]:
                condition = project.samplesDict[k]["cond"]
                cond_as_list = [x for x in condition.split(":")[1:]]
                os.chdir(fastq)
                for dir in cond_as_list:
                    if not os.path.exists(os.path.join(dir)):
                        os.mkdir(os.path.join(dir))
                    os.chdir(os.path.join(dir))
                path = "/".join(cond_as_list)
                cond_dir = os.path.join(fastq, path)
                dst = os.path.join(cond_dir, project.samplesDict[k]["file"])
                src = os.path.join(
                    project.samplesDict[k]["dir"], project.samplesDict[k]["file"]
                )
                if not os.path.exists(dst):
                    os.symlink(src, dst)
                    if "paired" in project.samplesDict[k]["seq"]:
                        if "_R1" in project.samplesDict[k]["file"]:
                            other = project.samplesDict[k]["file"].replace("_R1", "_R2")
                        elif "_R2" in project.samplesDict[k]["file"]:
                            other = project.samplesDict[k]["file"].replace("_R2", "_R1")
                        else:
                            prRed(
                                f"WARNING: Paired sample {project.samplesDict[k]} isn't named correctly. Check R1, R2 in filename"
                            )
                        dst = os.path.join(cond_dir, other)
                        src = os.path.join(project.samplesDict[k]["dir"], other)
                        os.symlink(src, dst)

        # link reference and annotation
        for setting in project.settingsList:
            for condition in setting:
                if ":".join(condition) in get_table_conditions():
                    continue  # proteomics: no genome files
                ref = get_by_path(project.settingsDict, condition + ["REFERENCE"])
                if os.path.isfile(ref):
                    if not os.path.exists(os.path.join(gen, os.path.basename(ref))):
                        os.symlink(
                            os.path.realpath(ref),
                            os.path.join(gen, os.path.basename(ref)),
                        )
                    f = os.path.join(gen, os.path.basename(ref))
                    rel = os.path.relpath(f, start=project.path)
                    setInDict(project.settingsDict, condition + ["REFERENCE"], rel)
                else:
                    prRed(
                        f"WARNING: reference path at {condition} is not correct, could not symlink, please do by hand"
                    )
                    setInDict(project.settingsDict, condition + ["REFERENCE"], "")

                decoy = get_by_path(project.settingsDict, condition + ["DECOY"])
                if os.path.isfile(decoy):
                    if not os.path.exists(os.path.join(gen, os.path.basename(decoy))):
                        os.symlink(
                            os.path.realpath(decoy),
                            os.path.join(gen, os.path.basename(decoy)),
                        )
                    f = os.path.join(gen, os.path.basename(decoy))
                    rel = os.path.relpath(f, start=project.path)
                    setInDict(project.settingsDict, condition + ["DECOY"], rel)
                else:
                    prRed(
                        f"WARNING: decoy path at {condition} is not correct, could not symlink, please do by hand if needed"
                    )
                    setInDict(project.settingsDict, condition + ["DECOY"], "")

                gtf = get_by_path(
                    project.settingsDict, condition + ["ANNOTATION", "GTF"]
                )
                if os.path.isfile(gtf):
                    if not os.path.exists(os.path.join(gen, os.path.basename(gtf))):
                        os.symlink(
                            os.path.realpath(gtf),
                            os.path.join(gen, os.path.basename(gtf)),
                        )
                    f = os.path.join(gen, os.path.basename(gtf))
                    rel = os.path.os.path.relpath(f, start=project.path)
                    setInDict(
                        project.settingsDict, condition + ["ANNOTATION", "GTF"], rel
                    )
                else:
                    prRed(
                        f"WARNING: GTF path at {condition} is not correct or not given, could not symlink"
                    )
                    setInDict(
                        project.settingsDict, condition + ["ANNOTATION", "GTF"], ""
                    )

                gff = get_by_path(
                    project.settingsDict, condition + ["ANNOTATION", "GFF"]
                )
                if os.path.isfile(gff):
                    if not os.path.exists(os.path.join(gen, os.path.basename(gff))):
                        os.symlink(
                            os.path.realpath(gff),
                            os.path.join(gen, os.path.basename(gff)),
                        )
                    f = os.path.join(gen, os.path.basename(gff))
                    rel = os.path.os.path.relpath(f, start=project.path)
                    setInDict(
                        project.settingsDict, condition + ["ANNOTATION", "GFF"], rel
                    )
                else:
                    prRed(
                        f"WARNING: GFF path at {condition} is not correct or not given, could not symlink"
                    )
                    setInDict(
                        project.settingsDict, condition + ["ANNOTATION", "GFF"], ""
                    )

    if project.mode == "modify":
        file = os.path.join(project.path, f"config_{project.name}.json")
        bakfile = os.path.join(
            project.path,
            f"config_{project.name}_{datetime.datetime.now().strftime('%Y%m%d_%H_%M_%S')}.json",
        )
        os.system(f"cp {file} {bakfile}")

    if project.subname:
        configfile = f"config_{'_'.join([project.name,project.subname])}.json"
    else:
        configfile = f"config_{project.name}.json"
    with open(os.path.join(project.path, configfile), "w") as jsonout:
        print(json.dumps(final_dict, indent=4), file=jsonout)
    os.remove(os.path.join(current_path, project.unfinished_config))
    print("\nStart MONSDA with\n")
    prGreen(f"   monsda -c {configfile} --directory ${{PWD}}\n\n")


def main():
    global project
    global guide
    project = PROJECT()
    guide = GUIDE()
    if args.samplesheet:
        if not str(args.samplesheet).lower().endswith((".csv", ".tsv", ".txt")):
            print("Samplesheet flag requires a .csv/.tsv/.txt file")
            exit()
        args.samplesheet = os.path.abspath(args.samplesheet)
        if not os.path.isfile(args.samplesheet):
            print(f"Samplesheet file not found: {args.samplesheet}")
            exit()
    if args.test:
        guide.testing = True
    if args.config:
        if not args.config.endswith(".json"):
            print("Session flag requires .json file")
            exit()
        file = os.path.join(current_path, args.config)
        config = file
    else:
        config = None
    if args.session:
        if not args.session.endswith(".pkl"):
            print("Session flag requires .pkl file")
            exit()
        project.unfinished_config = os.path.join(current_path, args.session)
        print_intro()
        continue_unfinished()
    else:
        prepare_project(template, config)


####################
####    MAIN    ####
####################

if __name__ == "__main__":
    main()
