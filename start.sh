#!/bin/bash
# chmod +x start.sh

set -e

source config.cfg

bash $SCRIPTS_DIR/shell/assembly.sh

bash $SCRIPTS_DIR/shell/mtDNA_filter.sh

# bash $SCRIPTS_DIR/shell/tree_builder.sh

# bash $SCRIPTS_DIR/shell/anotation.sh