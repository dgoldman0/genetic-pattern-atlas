"""Public release, map and parent-store pins for catalog and benchmark builds."""
from collections import defaultdict

CHROMS = tuple(range(1, 23))
COLLECTION = "5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b"
VERSIONS = {"adaptive_kinship": "0.6.0", "genetic_network": "0.10.0", "genetic_kinship": "0.2.7"}
PINS = {
    "catalog": {
        "parent": "5763ba50159e509afbb05b06bdb8907b73e14f7e8d13509e118ccf2d7992292c",
        "merge_manifest.tsv": "8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33",
        "panel.tsv": "2ef43b5927511c870bd68a6b56a82037a7723942233d4c96e307359027ee9302",
        "panel.npz": "f5c8f489ee9fa5c58b0970fbf0a49df093371b66f1750d52e92f1b3e5c70d98a",
    },
    "benchmark": {
        "parent": "caed6da65274db685350b4c4fc249fb5df8c9a285abb53b2c208adc7d3434aa1",
        "merge_manifest.tsv": "c8691e68fa17d422c22fa9d8fb837d7513ba1277d013c2606e8c0263f2624d76",
        "panel.tsv": "5891eb01b8ab02977fdcabad42f08533cc66adf627b4add344416d077c655e72",
        "panel.npz": "a70bafe04caf12dee94dc919898215ea4ba70a474bead531a4d26774a3589510",
    },
}
GRID = "8ded7425997160914c2f9b6e31350a6c1d9a6b9467daaca06fb66043f9a406d0"


REFIT_COLLECTION = "5d425938e5e2fcfd1a4af90c77b7a8faa437fa19b6bc5e8adb6f177e433e0fd2"
REFIT_GRAPH = "66c2e6fa6791ca7244814783ac76ebdd4cca0c81e6a85e9c5dface320fafef7e"
REFIT_PARENT = "49cb8adf07ded3829083b4cec941d9f2fc775d8873289ade61a6634e84edd115"


def population_pins(mode, collection):
    """Only the descriptive catalog was refitted. Preserve the frozen benchmark."""
    if collection == COLLECTION:
        return PINS[mode]
    if mode == "catalog" and collection == REFIT_COLLECTION:
        return dict(PINS["catalog"], parent=REFIT_PARENT)
    raise ValueError(f"Unregistered collection for {mode}: {collection}")


def grouped_templates(store):
    groups = defaultdict(lambda: defaultdict(list))
    for v in store.vertices.values():
        if v.builder == "short_ld":
            groups[v.chrom][(v.start_cm, v.end_cm)].append(v)
    if sorted(groups) != list(CHROMS):
        raise ValueError("Incomplete autosomal coverage")
    return groups
