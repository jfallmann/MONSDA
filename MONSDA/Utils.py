# Utils.py ---

# Code:
# import os, sys, inspect
# # realpath() will make your script run, even if you symlink it :)
# cmd_folder = os.path.dirname(os.path.realpath(os.path.abspath( inspect.getfile( inspect.currentframe() )) ))
# if cmd_folder not in sys.path:
#     sys.path.insert(0, cmd_folder)

#
# # Use this if you want to include modules from a subfolder
# cmd_subfolder = os.path.join(os.path.dirname(os.path.realpath(os.path.abspath( inspect.getfile( inspect.currentframe() )) )),"lib")
# if cmd_subfolder not in sys.path:
#     sys.path.insert(0, cmd_subfolder)
#
# # Info:
# # cmd_folder = os.path.dirname(os.path.abspath(__file__)) # DO NOT USE __file__ !!!
# # __file__ fails if the script is called in different ways on Windows.
# # __file__ fails if someone does os.chdir() before.
# # sys.argv[0] also fails, because it doesn't not always contain the path.

import collections
import filecmp
import functools
import gzip
import hashlib
import heapq
import inspect
import itertools
import json
import logging
import os
import re
import sys
import traceback as tb
from collections import OrderedDict, defaultdict
from io import StringIO
from operator import itemgetter

import numpy as np
from Bio import SeqIO


def setup_logger(scriptname):
    log = logging.getLogger(scriptname)
    lvl = log.level if log.level else "INFO"
    for handler in log.handlers[:]:
        handler.close()
        log.removeHandler(handler)
    os.makedirs("LOGS", exist_ok=True)
    handler = logging.FileHandler("LOGS/MONSDA.log", mode="a")
    handler.setFormatter(
        logging.Formatter(
            fmt="%(asctime)s %(levelname)-8s %(name)-12s %(message)s",
            datefmt="%m-%d %H:%M",
        )
    )
    log.addHandler(handler)
    handler = logging.StreamHandler()
    handler.setFormatter(
        logging.Formatter(
            fmt="%(asctime)s %(levelname)-8s %(name)-12s %(message)s",
            datefmt="%m-%d %H:%M",
        )
    )
    log.addHandler(handler)
    log.setLevel(lvl)
    return log


try:
    scriptname = (
        os.path.basename(inspect.stack()[-1].filename)
        .replace("Run", "")
        .replace(".py", "")
    )
    log = setup_logger(scriptname)
except Exception:
    exc_type, exc_value, exc_tb = sys.exc_info()
    tbe = tb.TracebackException(
        exc_type,
        exc_value,
        exc_tb,
    )
    print("".join(tbe.format()), file=sys.stderr)
    # Fallback logger if initialization fails (e.g., during testing)
    scriptname = "MONSDA"
    log = logging.getLogger(scriptname)
    log.setLevel(logging.INFO)


#  NestedDefaultDict
class NestedDefaultDict(collections.defaultdict):
    """NestedDefaultDict.

    Parameters
    ----------
    defaultdict : collections.defaultdict
        collections.defaultdict

    Returns
    -------
    NestedDefaultDict
        NestedDefaultDict
    """
    def __init__(self, *args, **kwargs):
        default_factory = NestedDefaultDict
        remaining_args = args
        if args and callable(args[0]):
            default_factory = args[0]
            remaining_args = args[1:]
        super(NestedDefaultDict, self).__init__(
            default_factory, *remaining_args, **kwargs
        )

    def __repr__(self):
        return repr(dict(self))

    def merge(self, *args):
        self = merge_dicts(self, *args)


class ConfigError(ValueError):
    """Invalid configuration, check_run lets it through instead of logging it."""


# Wrapper
def check_run(func: callable) -> callable:
    """check_run.

    Parameters
    ----------
    func : callable
        function to wrap

    Returns
    -------
    callable
        function wrapper
    """
    @functools.wraps(func)
    def func_wrapper(*args, **kwargs):
        logid = scriptname + ".Collection_func_wrapper: "
        try:
            return func(*args, **kwargs)

        except ConfigError:
            raise
        except ValueError as e:
            # Handle sample not found errors gracefully
            error_msg = str(e)
            if "sample" in error_msg.lower() and "not found" in error_msg.lower():
                log.error(logid + error_msg)
                log.error(logid + "STOPPING: Processing stopped due to missing samples")
                sys.exit(1)
            else:
                # Re-raise other ValueError exceptions
                exc_type, exc_value, exc_tb = sys.exc_info()
                tbe = tb.TracebackException(
                    exc_type,
                    exc_value,
                    exc_tb,
                )
                log.error(logid + "".join(tbe.format()))
        except Exception:
            exc_type, exc_value, exc_tb = sys.exc_info()
            tbe = tb.TracebackException(
                exc_type,
                exc_value,
                exc_tb,
            )
            log.error(logid + "".join(tbe.format()))

    return func_wrapper


@check_run
def rmempty(check: list) -> list:
    """remove empty files from list.

    Parameters
    ----------
    check : list
        files to check

    Returns
    -------
    list
        list of non-empty files
    """
    return [x for x in check if os.path.isfile(x)]


@check_run
def comment_remover(
    textlist: list,
) -> list:  # inspired by https://stackoverflow.com/questions/241327/remove-c-and-c-comments-using-python
    """remove comments from list of strings

    Parameters
    ----------
    textlist : list
        list of strings to remove comments from 

    Returns
    -------
    list
        list of strings without comments
    """
    def replacer(match):
        s = match.group(0)
        if s.startswith("/"):
            pass  # Do nothing
        else:
            return s

    pattern = re.compile(
        r'//.*?$|/\*.*?\*/|\'(?:\\.|[^\\\'])*\'|"(?:\\.|[^\\"])*"',
        re.DOTALL | re.MULTILINE,
    )
    cleaned = [re.sub(pattern, replacer, x) for x in textlist]
    return [line for line in cleaned if line.strip()]


##############################
#########Python Subs##########
##############################
@check_run
def dict_inst(d: object) -> bool:
    """check if instance is a dictionary.

    Parameters
    ----------
    d : object
        object to check

    Returns
    -------
    bool
        object is a dictionary or not
    """
    logid = scriptname + ".Collection_dict_inst: "
    if (
        isinstance(d, dict)
        or isinstance(d, OrderedDict)
        or isinstance(d, defaultdict)
        or isinstance(d, NestedDefaultDict)
    ):
        return True


@check_run
def get_from_dict(dataDict:dict, mapList:list) -> list:
    """get value from dictionary by list of keys

    Parameters
    ----------
    dataDict : dict
        dictionary to search
    mapList : list
        list of keys to search for

    Returns
    -------
    list
        list of values
    """
    logid = scriptname + ".Collection_get_from_dict: "
    log.debug(logid + "MAPLIST: " + str(mapList) + "\tDict: " + str(dataDict))
    ret = dataDict
    for k in mapList:
        log.debug(logid + "k: " + str(k))
        if dataDict.get(k):
            dataDict = dataDict[k]
            log.debug(logid + "sub_dict: " + str(dataDict))
        else:
            return list([])
    if ret != dataDict:
        log.debug(logid + "RET: " + str(dataDict))
        return list([dataDict])
    else:
        log.debug(logid + "RET: " + str(list([])))
        return list([])


@check_run
def yield_from_dict(key:str, dictionary:dict) -> dict.values:
    """yield values from dictionary by key

    Parameters
    ----------
    key : str
        key to search for
    dictionary : dict
        dictionary to search

    Returns
    -------
    dict.values
        values from dictionary

    Yields
    ------
    Iterator[dict.values]
        values from dictionary
    """
    for k, v in dictionary.items():
        if k == key:
            yield v
        elif dict_inst(v):
            for result in yield_from_dict(key, v):
                yield result
        elif isinstance(v, list):
            for d in v:
                if dict_inst(d):
                    for result in yield_from_dict(key, d):
                        yield result


@check_run
def sub_dict(dataDict:dict, mapList:list) -> dict:
    """get sub dictionary from dictionary by list of keys

    Parameters
    ----------
    dataDict : dict
        dictionary to search
    mapList : list
        list of keys to search for

    Returns
    -------
    dict
        sub dictionary
    """
    logid = scriptname + ".Collection_sub_dict: "
    log.debug(logid + str(mapList))
    ret = dataDict
    for k in mapList:
        log.debug(logid + "k: " + str(k))
        if k in ret:
            ret = ret[k]
            if not dict_inst(ret):
                ret = {k: ret}
        else:
            log.debug(logid + "No k in dict")
            return dict()
    return ret


@check_run
def subset_dict(dataDict:dict, mapList:list) -> dict:
    """subset dictionary by list of keys

    Parameters
    ----------
    dataDict : dict
        dictionary to search
    mapList : list
        list of keys to search for

    Returns
    -------
    dict
        subset dictionary
    """
    logid = scriptname + ".Collection_subset_dict: "
    log.debug(logid + str(mapList))
    parse = sub_dict(dataDict, mapList)
    ret = {}
    nested_set(ret, mapList, parse)
    log.debug(logid + str(ret))
    return ret


@check_run
def nested_set(dic:dict, keys:str, value:str) -> dict:
    """create nested dictionary

    Parameters
    ----------
    dic : dict
        dictionary to create
    keys : str
        keys to create
    value : str
        value to set

    Returns
    -------
    dict
        nested dictionary
    """
    for key in keys[:-1]:
        dic = dic.setdefault(key, {})
    dic[keys[-1]] = value


@check_run
def merge_dicts(d:dict, u:dict) -> dict:
    """merge two dictionaries

    Parameters
    ----------
    d : dict
        dictionary to merge
    u : dict
        dictionary to merge

    Returns
    -------
    dict
        merged dictionary
    """
    # https://stackoverflow.com/questions/3232943/update-value-of-a-nested-dictionary-of-varying-depth
    # python 3.8+ compatibility
    try:
        collectionsAbc = collections.abc
    except AttributeError:
        collectionsAbc = collections

    for k, v in u.items():
        dv = d.get(k, {})
        if not isinstance(dv, collectionsAbc.Mapping):
            d[k] = v
        elif isinstance(v, collectionsAbc.Mapping):
            d[k] = merge_dicts(dv, v)
        else:
            d[k] = v
    return d


@check_run
def keysets_from_dict(
    dictionary:dict, search:str=None) -> list:  # Only works for equal depth keysets, needs tweaking for other use cases
    """create keysets from dictionary

    Parameters
    ----------
    dictionary : dict
        dictionary to search
    search : str, optional
        key to search for, by default None
    
    Returns
    -------
    list
        list of keysets
    """
    logid = scriptname + ".Collection_keysets_from_dict: "

    keylist = list()
    if dict_inst(dictionary):
        for k, v in keys_from_dict(dictionary, search).items():
            keylist.append(v)
        log.debug(logid + "kl:" + str(keylist))
        combis = list()
        for i in range(1, len(keylist) + 1):
            subkeylist = keylist[0:i]
            combis.extend(list(itertools.product(*subkeylist)))
        log.debug(logid + "cs:" + str(combis))
        ret = list()
        for combi in combis:
            check = sub_dict(dictionary, combi)
            log.debug(logid + "checking: " + str(check))
            if (
                isvalid(check)
                and (isinstance(check, dict) and check.get("SAMPLES"))
                or isinstance(check, str)
            ):
                log.debug(logid + "found: " + str(combi))
                ret.append(combi)
        return ret
    else:
        return keylist


@check_run
def keys_from_dict(dictionary:dict, search:str=None, save:str=None, first:bool=True, lvl:int=0) -> collections.defaultdict(list): # type: ignore
    """get keys from dictionary

    Parameters
    ----------
    dictionary : dict, optional
        dictionary to search        
    search : str, optional
        key to search, by default None
    save:str, optional
        save keys, by default None
    first:bool
        first run, by default True
    lvl:int
        level of dictionary, by default 0

    Returns
    -------
    collections.defaultdict[list]
        dictionary of keys
    """
    logid = scriptname + ".Collection_keys_from_dict: "

    if first:
        first = False
        end = depth(dictionary)
        save = defaultdict(list)
        log.debug(logid + "TOTALDEPTH:" + str(end))

    if dict_inst(dictionary):
        log.debug(logid + "dictDEPTH: " + str(depth(dictionary)))
        log.debug(logid + "dictLEVEL: " + str(lvl))
        for k, v in dictionary.items():
            if not search or (search and k != search):
                save[lvl].append(k)
                log.debug(logid + "TMPSAVE: " + str(save))
                if dict_inst(v):
                    save = keys_from_dict(v, search, save, first, lvl + 1)
                else:
                    continue
            else:
                log.debug(logid + "Found search: " + str(save))
                return save
        return save
    else:
        return save


@check_run
def depth(d:dict) -> int:
    """get depth of dictionary

    Parameters
    ----------
    d : dict
        dictionary to check

    Returns
    -------
    int
        depth of dictionary
    """
    if dict_inst(d):
        return 1 + (max(map(depth, d.values())) if d else 0)
    return 0


@check_run
def list_all_keys_of_dict(dictionary:dict) -> dict.keys:
    """list all keys of dictionary

    Parameters
    ----------
    dictionary : dict
        dictionary to search

    Returns
    -------
    dict.keys
        keys of dictionary

    Yields
    ------
    Iterator[dict.keys]
        keys of dictionary
    """
    logid = scriptname + ".Collection_list_all_keys_of_dict: "
    for key, value in dictionary.items():
        if type(value) is dict:
            yield key
            yield from list_all_keys_of_dict(value)
        else:
            yield key


@check_run
def list_all_values_of_dict(dictionary:dict) -> dict.values:
    """list all values of dictionary

    Parameters
    ----------
    dictionary : dict
        dictionary to search

    Returns
    -------
    dict.values
        values of dictionary

    Yields
    ------
    Iterator[dict.values]
        values of dictionary
    """
    if dict_inst(dictionary):
        for key, value in dictionary.items():
            if dict_inst(value):
                yield from list_all_values_of_dict(value)
            else:
                yield (key, value)
    else:
        yield dictionary


@check_run
def find_all_values_on_key(key:str, dictionary:dict) -> dict.values:
    """find all values on key

    Parameters
    ----------
    key : str
        key to search for
    dictionary : dict
        dictionary to search

    Returns
    -------
    dict.values
        values of dictionary

    Yields
    ------
    Iterator[dict.values]
        values of dictionary
    """
    if dict_inst(dictionary):
        for k, v in dictionary.items():
            if dict_inst(v):
                yield from find_all_values_on_key(key, v)
            elif k == key:
                yield v

    else:
        return dictionary


@check_run
def find_key_for_value(val:str, dictionary:dict) -> dict.keys:
    """get key for value

    Parameters
    ----------
    val : str
        value to search for
    dictionary : dict
        dictionary to search

    Returns
    -------
    dict.keys
        keys of dictionary

    Yields
    ------
    Iterator[dict.keys]
        keys of dictionary
    """
    logid = scriptname + ".Collection_find_key_for_value: "
    log.debug(logid + "VAL: " + str(val) + " Dict: " + str(dictionary))
    if dict_inst(dictionary):
        for k, v in dictionary.items():
            log.debug(logid + "DICT: " + str(k) + " ; " + str(v))
            if dict_inst(v):
                log.debug(logid + "item" + str(v))
                yield from find_key_for_value(val, v)
            else:
                contains = False
                try:
                    contains = val in v
                except TypeError:
                    contains = False
                if v == val or contains:
                    yield k
    else:
        return dictionary


@check_run
def value_extract(key:str, var:object) -> dict.values:
    """extract values from dictionary

    Parameters
    ----------
    key : str
        key to search for
    var : object
        object to search

    Returns
    -------
    dict.values
        values of dictionary

    Yields
    ------
    Iterator[dict.values]
        values of dictionary
    """
    logid = scriptname + ".Collection_value_extract: "
    log.debug(logid + str(var))
    if hasattr(var, "items"):
        for k, v in var.items():
            if k == key:
                yield v
            if dict_inst(v):
                for result in value_extract(key, v):
                    yield result
            elif isinstance(v, list):
                for d in v:
                    for result in value_extract(key, d):
                        yield result


@check_run
def find_innermost_value_from_dict(dictionary:dict) -> dict.values:
    """get innermost value from dictionary

    Parameters
    ----------
    dictionary : dict
        dictionary to search

    Returns
    -------
    dict.values
        innermost value of dictionary
    """
    logid = scriptname + ".Collection_find_innermost_value_from_dict: "
    if dict_inst(dictionary):
        for k, v in dictionary.items():
            if dict_inst(v):
                return find_innermost_value_from_dict(v)
            else:
                return v
    else:
        return dictionary


@check_run
def removekey(d:dict, key:str) -> dict:
    """remove key from dictionary

    Parameters
    ----------
    d : dict
        dictionary to remove key from
    key : str
        key to remove

    Returns
    -------
    dict
        dictionary without key
    """
    logid = scriptname + ".Collection_removekey: "
    r = dict(d)
    del r[key]
    return r


@check_run
def getlowest_list(a:list, n:int) -> list:
    """get lowest values from list

    Parameters
    ----------
    a : list
        list to search
    n : int
        value to compare to

    Returns
    -------
    list
        np.partition of list
    """
    if n > len(a) - 1:
        b = len(a) - 1
    else:
        b = n
    if len(a) > 0 and n > 0:
        return list(np.partition(a, b)[:n])
    else:
        return list(None for i in range(n))


@check_run
def gethighest_list(a:list, n:int) -> list:
    """get highest values from list

    Parameters
    ----------
    a : list
        list to search
    n : int
        value to compare to

    Returns
    -------
    list
        np.partition of list
    """
    if len(a) - n < 0:
        b = len(a) - 1
    else:
        b = len(a) - n
    if len(a) > 0 and n > 0:
        return list(np.partition(a, b)[-n:])
    else:
        return list(None for i in range(n))


@check_run
def getlowest_dict(a:dict, n:int) -> dict:
    """get lowest values from dictionary

    Parameters
    ----------
    a : dict
        dictionary to search
    n : int
        value to compare to

    Returns
    -------
    dict
        dictionary of lowest values
    """
    if n > len(a):
        b = len(a)
    else:
        b = n
    if len(a) > 0:
        return dict(heapq.nsmallest(b, a.items(), key=itemgetter(1)))
    else:
        return dict({i: None for i in range(n)})


@check_run
def gethighest_dict(a:dict, n:int) -> dict:
    """get highest values from dictionary

    Parameters
    ----------
    a : dict
        dictionary to search
    n : int
        value to compare to   

    Returns
    -------
    dict
        dictionary of highest values
    """
    if n > len(a):
        b = len(a)
    else:
        b = n
    if len(a) > 0:
        return dict(heapq.nlargest(b, a.items(), key=itemgetter(1)))
    else:
        return dict({i: None for i in range(n)})


@check_run
def toarray(file:str, ulim:int) -> np.array:
    """convert file to np.array

    Parameters
    ----------
    file : str
        file to convert
    ulim : int
        column to convert           

    Returns
    -------
    np.array
        array of file
    """
    x = np.loadtxt(
        str(file),
        usecols=(ulim),
        delimiter="\t",
        unpack=True,
        converters={
            ulim: lambda s: convertcol(s.decode("utf-8") if isinstance(s, bytes) else s)
        },
    )
    return x


@check_run
def convertcol(entry:str) -> float:
    """convert column to float

    Parameters
    ----------
    entry : str
        entry to convert

    Returns
    -------
    float
        converted entry
    """
    if isinvalid(entry):
        return np.nan
    else:
        return float(entry)


@check_run
def isvalid(x:str=None) -> bool: # type: ignore
    """check if value is valid

    Parameters
    ----------
    x : str, optional
        value to check, by default None

    Returns
    -------
    bool
        check if value is valid
    """
    if x:
        if x in ("None", "nan", "none", "NA", "NAN") or x is None or x is np.nan:
            return False
        else:
            return True
    else:
        return False


@check_run
def isinvalid(x:str=None) -> bool: # type: ignore
    """check if value is invalid

    Parameters
    ----------
    x : str, optional
        value to check, by default None

    Returns
    -------
    bool
        check if value is invalid
    """
    if x:
        if x in ("None", "nan", "none", "NA", "NAN") or x is None or x is np.nan:
            return True
        else:
            return False
    else:
        return True


@check_run
def makeoutdir(outdir:str) -> str:
    """make output directory

    Parameters
    ----------
    outdir : str
        directory to create

    Returns
    -------
    str
        directory
    """
    if not os.path.isabs(outdir):
        outdir = os.path.abspath(outdir)
    if not os.path.exists(outdir):
        os.makedirs(outdir)
    return outdir


@check_run
def parseseq(sequence:str) -> StringIO:
    """parse sequence

    Parameters
    ----------
    sequence : str
        string to parse

    Returns
    -------
    StringIO
        StringIO object of sequence
    """
    if isinstance(sequence, StringIO):
        seq = sequence

    elif isinstance(sequence, str) and os.path.isfile(sequence):
        if ".gz" in sequence:
            seq = gzip.open(sequence, "rt")
        else:
            seq = open(sequence, "rt")
    else:
        header = ">Seq1:default:nochrom:(.)"
        s = sequence
        seq = StringIO("{header}\n{s}".format(header=header, s=s))

    return seq


@check_run
def npprint(a:np.array, o:str=None) -> str:  # type: ignore  # , format_string ='{0:.2f}'):
    """print np.array

    Parameters
    ----------
    a : _type_, optional
        np.array
        
    o : str, optional
        output file, by default None    

    Returns
    -------
    str
        output string
    """
    out = ""
    it = np.nditer(a, flags=["f_index"])
    while not it.finished:
        out += "%d\t%0.7f" % (it.index + 1, it[0]) + "\n"
        it.iternext()
    if o:
        o.write(bytes(out, encoding="UTF-8"))
    else:
        print(out)


@check_run
def idfromfa(id:str) -> list:
    """get id from fasta

    Parameters
    ----------
    id : str
        header of fasta

    Returns
    -------
    list
        list of id values
    """
    goi, chrom, strand = [None, None, None]
    try:
        parts = id.split(":", 1)
        goi = parts[0]
        chrom_info = parts[1]
        chrom = chrom_info.split(".", 1)[0]
        sm = re.search(r"\(([+-])\)", id)
        strand = sm.group(1) if sm else "na"
    except Exception:
        print(
            "Fasta header is not in expected format, you will loose information on strand and chromosome"
        )
        goi = id
        chrom, strand = ["na", "na"]

    if goi and chrom and strand:
        return [str(goi), str(chrom), str(strand)]
    else:
        sys.exit(
            "Could not assign any value from fasta header, please check your fasta files"
        )


@check_run
def cluster2trna(seqs:str) -> collections.OrderedDict:
    """convert cluster to tRNA

    Parameters
    ----------
    seqs : str
        sequences to convert

    Returns
    -------
    collections.OrderedDict
        dictionary of clusters and tRNAs
    """
    translater = collections.OrderedDict()
    translater["cluster"] = collections.OrderedDict()
    translater["tRNA"] = collections.OrderedDict()

    for fa in SeqIO.parse(seqs, "fasta"):
        head = str(
            fa.id
        ).upper()  # cluster1:chr19.tRNA5-LysCTT(+) cluster2:NC_007091.3.tRNA25-ArgTCT
        cluster, info = head.split(":")
        chrom, trna = (info.split(".")[0], info.split(".")[-1].split("(")[0])
        strand = "u"
        if "(+)" in info or "(-)" in info:
            strand = re.sub("[()]", "_", info.split(".")[-1]).split("_")[1]

        if cluster in translater["cluster"]:
            translater["cluster"][cluster].append(trna)
        else:
            translater["cluster"][cluster] = list()
            translater["cluster"][cluster].append(trna)
        if chrom in translater["tRNA"]:
            if strand in translater["tRNA"][chrom]:
                translater["tRNA"][chrom][strand].append(trna)
            else:
                translater["tRNA"][chrom][strand] = list()
                translater["tRNA"][chrom][strand].append(trna)
        else:
            translater["tRNA"][chrom] = collections.OrderedDict()
            translater["tRNA"][chrom][strand] = list()
            translater["tRNA"][chrom][strand].append(trna)

    return translater


@check_run
def check_ref(reference:str) -> str:
    """check reference

    Parameters
    ----------
    reference : str
        reference to check

    Returns
    -------
    str
        checked reference
    """
    if os.path.exists(os.path.abspath(reference)):
        return reference
    elif os.path.exists(os.path.abspath(reference + ".gz")):
        return reference + ".gz"
    elif os.path.exists(os.path.abspath(reference + ".bgz")):
        return reference + ".bgz"


def without_comments(config):
    """a config that was loaded, without its keys ``comment``

    They hold text for the user, as in template_base_commented.json. Nothing that
    checks the config or generates a workflow from it has to know them.
    """
    if not dict_inst(config):
        return config
    return {k: without_comments(v) for k, v in config.items() if k != "comment"}


@check_run
def link_bgz_to_gz(config: dict) -> dict:
    """Replace .bgz file paths in config with .gz symlinks

    Walks the config recursively, for every string value pointing to an
    existing .bgz file a sibling symlink with .gz ending is created
    (bgzip is gzip compatible) and the config value is replaced by the
    .gz path, so all tools relying on .gz endings work transparently.

    Parameters
    ----------
    config : dict
        config to check

    Returns
    -------
    dict
        config with .bgz paths replaced by .gz symlinks
    """
    logid = scriptname + ".Utils_link_bgz_to_gz: "

    def _fix(val):
        if isinstance(val, str) and val.endswith(".bgz"):
            if not os.path.isfile(val):
                log.warning(
                    logid
                    + f"{val} is not a readable file (missing or dangling link?), cannot link to .gz"
                )
                return val
            gz = val[: -len(".bgz")] + ".gz"
            if os.path.isfile(gz):
                log.info(logid + f"Using existing {gz} instead of {val}")
                return gz
            if os.path.lexists(gz):
                log.warning(
                    logid
                    + f"{gz} exists but is no readable file (broken link?), keeping {val}"
                )
                return val
            try:
                os.symlink(os.path.basename(val), gz)
                log.info(logid + f"Linked {val} to {gz} for .gz compatibility")
            except OSError as e:
                log.warning(
                    logid + f"Could not link {val} to {gz}: {e}, keeping .bgz path"
                )
                return val
            return gz
        return val

    for key, value in config.items():
        if isinstance(value, dict):
            link_bgz_to_gz(value)
        elif isinstance(value, list):
            config[key] = [_fix(v) for v in value]
        else:
            config[key] = _fix(value)
    return config


@check_run
def multi_replace(repl:str, text:str) -> str:
    """replace multiple strings

    Parameters
    ----------
    repl : str
        replacement string
    text : str
        string to replace

    Returns
    -------
    str
        string with replacements
    """
    # Create a regular expression from the dictionary keys
    regex = re.compile(r"\b(%s)\b" % "|".join(map(re.escape, repl.keys())))

    # For each match, look-up corresponding value in dictionary
    return regex.sub(lambda mo: repl[mo.string[mo.start() : mo.end()]], text)


@check_run
def makelogdir(logdir:str) -> str:
    """make log directory

    Parameters
    ----------
    logdir : str
        directory to create

    Returns
    -------
    str
        directory
    """
    if not os.path.isabs(logdir):
        logdir = os.path.abspath(logdir)
    if not os.path.exists(logdir):
        os.makedirs(logdir)
    return logdir


def path_for_name(path, reference):
    """a file an index is made of, as the name of the index holds it

    INDICES lies next to the reference, and GENOMES can be a link to the one of
    another analysis directory. A file below the directory of the reference is
    the same one there: the text of the config, as for the reference itself. Any
    other can be another file in each directory: the absolute path. The paths are
    compared as they are written, no link is followed.
    """
    if not path or not reference:
        return path
    refdir, full = os.path.dirname(os.path.abspath(reference)), os.path.abspath(path)
    return path if os.path.commonpath([refdir, full]) == refdir else full


@check_run
def get_dict_hash(d:dict) -> str:
    """get hash of dictionary

    Parameters
    ----------
    d : dict
        dictionary to hash

    Returns
    -------
    str
        hash of dictionary
    """
    logid = scriptname + ".get_dict_hash: "
    log.debug(logid + "INPUT DICT: " + str(d))
    ret = str(hashlib.sha256(bytes(str(sorted(d.items())), "utf-8")).hexdigest())
    log.debug(logid + "HASH: " + ret)
    return ret


@check_run
def add_to_innermost_key_by_list(addto:dict, toadd:str, keylist:list) -> dict:
    """add to innermost key by list

    Parameters
    ----------
    addto : dict
        dictionary to add to
    toadd : str
        what to add
    keylist : list
        list of keys to add to

    Returns
    -------
    dict
        dictionary with added values
    """
    logid = scriptname + ".add_to_innermost_key_by_list: "
    log.debug(logid + str(addto) + ", " + str(toadd))

    if not keylist:
        return addto
    nested_set(addto, keylist, toadd)
    return addto


# Tools that cannot run with their default options. Maps tool key to the
# option keys that must carry a given flag, plus the reason shown to the user.
MANDATORY_TOOL_OPTIONS = {
    "segemehlbisulfite": {
        "flag": "-F",
        "keys": ["INDEX", "MAP"],
        "hint": (
            "segemehl needs the bisulfite protocol flag '-F 1' (Lister/MethylC-seq,"
            " directional) or '-F 2' (Cokus/BS-seq, non-directional). Without it no"
            " second index is built and mapping stalls on an interactive prompt."
            " The same value has to be set for INDEX and MAP."
        ),
    },
}
MANDATORY_TOOL_OPTIONS["segemehl2bisulfite"] = MANDATORY_TOOL_OPTIONS[
    "segemehlbisulfite"
]
MANDATORY_TOOL_OPTIONS["segemehl3bisulfite"] = MANDATORY_TOOL_OPTIONS[
    "segemehlbisulfite"
]


@check_run
def collect_tool_options(config: dict, tool: str) -> list:
    """Collect every OPTIONS dict configured for one tool, across all conditions.

    Parameters
    ----------
    config : dict
        the loaded MONSDA config
    tool : str
        tool key as used in the TOOLS section, e.g. 'segemehl3bisulfite'

    Returns
    -------
    list
        list of OPTIONS dicts found for that tool
    """
    found = list()

    def _walk(node):
        if not dict_inst(node):
            return
        for k, v in node.items():
            if k == tool and dict_inst(v) and "OPTIONS" in v:
                found.append(v["OPTIONS"])
            else:
                _walk(v)

    _walk(config)
    return found


@check_run
def check_tool_options(config: dict) -> list:
    """Validate options of tools that have no usable defaults.

    Returns a list of human readable problem descriptions, empty if the config
    is fine.
    """
    logid = scriptname + ".Utils_check_tool_options: "
    problems = list()

    for tool, req in MANDATORY_TOOL_OPTIONS.items():
        for options in collect_tool_options(config, tool):
            missing = [
                key
                for key in req["keys"]
                if req["flag"] not in str(options.get(key, ""))
            ]
            if missing:
                problems.append(
                    f"{tool}: option(s) {', '.join(missing)} must contain"
                    f" '{req['flag']}'. {req['hint']}"
                )

    log.debug(logid + str(problems))
    return problems


@check_run
def write_if_different(filepath, content):
    logid = scriptname + ".Utils_write_if_different: "
    temp_filepath = filepath + ".temp"
    with open(temp_filepath, "w") as temp_file:
        temp_file.write(content)
    if os.path.exists(filepath):
        cmp = filecmp.cmp(temp_filepath, filepath, shallow=False)
        if not cmp:
            log.debug(f"{logid} Filecompare {cmp}, writing to {filepath}")
            os.rename(filepath, filepath + ".bak")
            os.rename(temp_filepath, filepath)
        else:
            os.remove(temp_filepath)
    else:
        os.rename(temp_filepath, filepath)


@check_run
def dump_if_different(filepath, content):
    logid = scriptname + ".Utils_dump_if_different: "
    temp_filepath = filepath + ".temp"
    with open(temp_filepath, "w") as temp_file:
        json.dump(content, temp_file)
    if os.path.exists(filepath):
        cmp = filecmp.cmp(temp_filepath, filepath, shallow=False)
        if not cmp:
            log.debug(f"{logid} Filecompare {cmp}, writing to {filepath}")
            os.rename(filepath, filepath + ".bak")
            os.rename(temp_filepath, filepath)
        else:
            os.remove(temp_filepath)
    else:
        os.rename(temp_filepath, filepath)


#
# Utils.py ends here
