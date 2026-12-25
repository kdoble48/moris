import argparse
import os
import sys

from .config import BACKENDS, ConfigError, load_config


def main() -> None:
    parser = argparse.ArgumentParser(prog="moris_cad.mcp_server", description="MCP server for Moris, over stdin and stdout.")
    parser.add_argument("--config", default=os.environ.get("MORIS_CAD_CONFIG"), help="JSON settings file")
    parser.add_argument("--workspace", help="the only folder the server reads and writes")
    parser.add_argument("--backend", choices=BACKENDS)
    parser.add_argument("--moris-binary", help="Moris executable for the local backend")
    parser.add_argument("--docker-image", help="image for the docker backend")
    options = vars(parser.parse_args())
    try:
        config = load_config(options.pop("config"), **options)
    except ConfigError as error:
        sys.exit(f"moris_cad.mcp_server: {error}")

    from .server import serve

    serve(config)


if __name__ == "__main__":
    main()
