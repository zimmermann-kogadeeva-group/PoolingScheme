#!/usr/bin/env python

import argparse
import sys

from .schemes import Schemes, check_scheme


class SplitArgsInt(argparse.Action):
    def __call__(self, parser, namespace, values, option_string=None):
        setattr(namespace, self.dest, [int(x) for x in values.split(',')])


class Interface(object):

    def __init__(self):
        parser = argparse.ArgumentParser(
            description="Tool for pooling schemes",
            usage='''schemes.py <command> [<args>]

Options:
   gen                  Generate a new scheme
   check                Check a pooling scheme
   all_sizes            Get an array of all sizes
   optimal_scheme       Generates the best scheme based on output from al_sizes
''')
        parser.add_argument('command', help='Subcommand to run')
        # parse_args defaults to [1:] for args, but you need to
        # exclude the rest of the args too, or validation will fail
        args = parser.parse_args(sys.argv[1:2])
        if not hasattr(self, args.command):
            print("Unrecognized command")
            parser.print_help()
            exit(1)
        # use dispatch pattern to invoke method with same name
        getattr(self, args.command)()

    def gen(self):
        parser = argparse.ArgumentParser(
            description="Generate a new scheme")

        parser.add_argument("num_pools", type=int, 
                help="Number of pools")
        parser.add_argument("num_repl", type=int, 
                help="Number of replicates")
        parser.add_argument("overlap", type=int, 
                help="Overlap between rows in pooling scheme")
        parser.add_argument("save", 
                help="Filename")
        parser.add_argument("--start", default=0, type=int, 
                help="Start index from list of possible rows")
        parser.add_argument("--alg", default="normal", 
                help="Type of algorithm to use to generate a pooling scheme")
        parser.add_argument("--cap", type=int, 
                help="Limit on the number of compounds within a single pool")
        parser.add_argument("--seed", type=int, 
                help="Seed for shuffling the possible rows in pooling scheme")

        # now that we're inside a subcommand, ignore the first
        # TWO argvs, ie the command (git) and the subcommand (commit)
        args = parser.parse_args(sys.argv[2:])

        cap = None if args.cap == 0 else args.cap
        seed = None if args.seed == 0 else args.seed
        s = Schemes(args.num_pools, args.num_repl, args.overlap, cap, seed=seed)
        s.get_new_scheme(args.start, args.alg, save=args.save)

    def check(self):
        parser = argparse.ArgumentParser(
            description="Checks a pooling scheme")

        parser.add_argument("filename", 
                help="File containing the pooling scheme")
        parser.add_argument("overlap", type=int, 
                help="Overlap between rows in pooling scheme")
        args = parser.parse_args(sys.argv[2:])

        new_scheme = np.loadtxt(args.filename)
        if check_scheme(new_scheme, args.overlap):
            print("Scheme satisfies all conditions")
        else:
            print("Scheme doesn't satisfy all conditions")

    def all_sizes(self):
        parser = argparse.ArgumentParser(
            description="Get sizes of all possible schemes")

        parser.add_argument("num_pools", type=int, 
                help="Number of pools")
        parser.add_argument("num_repl", type=int, 
                help="Number of replicates")
        parser.add_argument("overlap", type=int, 
                help="Overlap between rows in pooling scheme")
        parser.add_argument("save", 
                help="Filename")
        parser.add_argument("--alg", default="normal",
                help="Type of algorithm to use to generate a pooling scheme")
        parser.add_argument("--cap", type=int, 
                help="Limit on the number of compounds within a single pool")
        parser.add_argument("--seed", type=int, 
                help="Seed for shuffling the possible rows in pooling scheme")
        args = parser.parse_args(sys.argv[2:])

        cap = None if args.cap == 0 else args.cap
        seed = None if args.seed == 0 else args.seed
        s = Schemes(args.num_pools, args.num_repl, args.overlap, cap, seed=seed)
        s.get_all_sizes(args.alg, args.save)

    def optimal_scheme(self):
        parser = argparse.ArgumentParser(
            description="Generates the best scheme based on output from get_al_sizes")
        parser.add_argument("num_drugs", type=int, 
                help="Number of drugs")
        parser.add_argument("num_pools", action=SplitArgsInt, 
                help="Comma separated list of number of pools")
        parser.add_argument("num_repl", type=int, 
                help="Number of replicates")
        parser.add_argument("overlap", type=int, 
                help="Overlap between rows in pooling scheme")
        parser.add_argument("save", 
                help="Filename to save new scheme")
        parser.add_argument("--alg", default="normal",
                help="Type of algorithm to use to generate a pooling scheme")
        parser.add_argument("--cap", type=int, 
                help="Limit on the number of compounds within a single pool")
        parser.add_argument("--seed", type=int,
                help="Seed for shuffling the possible rows in pooling scheme.")
        parser.add_argument("--dir", default="./", 
                help="Path to files with output from all_sizes")

        args = parser.parse_args(sys.argv[2:])

        fs = [(f"{args.dir}/{args.alg}_n{x}_r{args.num_repl}_m{args.overlap}"
               f"_cap{args.cap}_s{args.seed}.json") for x in args.num_pools]
        cap = None if args.cap == 0 else args.cap
        data = []
        for num_pools, f in zip(args.num_pools, fs):
            if path.isfile(f):
                with open(f, "r") as fh:
                    data.append(json.load(fh))
            else:
                s = Schemes(num_pools, args.num_repl, args.overlap, cap)
                data.append(s.get_all_sizes(args.alg, f))         

        header = get_optimal_scheme(data, args.num_drugs)
        ns = Schemes(**header)
        ns.get_new_scheme(header["start_idx"], header["alg"], save=args.save)
        

if __name__ == "__main__":
    Interface()


