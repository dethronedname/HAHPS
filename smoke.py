"""Small local example of the HAHPS search API. No external model or MD engine."""
from hahps.program import library
from hahps.engine import integrate
from hahps.model import Chain
from hahps.search import RandomWithoutReplacement, anytime_trace


def main():
    lib = library()
    print("Raw and normalized programs:", sum(map(len,lib.values())), len(lib))
    model = Chain(3)
    def objective(key):
        out = integrate(model,lib[key][0],.025,.4,.2)
        if out["failure"]:
            return float("inf")
        energy = out["energies"]
        return float(abs(energy-energy[0]).max())
    trace = anytime_trace(RandomWithoutReplacement(sorted(lib),43),objective,4)
    for row in trace:
        print(row)
    assert len(trace)==4 and trace[-1]["best"]<float("inf")


if __name__ == "__main__":
    main()
