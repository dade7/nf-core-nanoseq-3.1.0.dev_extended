// One-time installation of the AnnotSV human annotations (several GB) into a version pinned directory.
// storeDir: runs only if params.annotsv_cache/<name> does not exist yet; later runs reuse it.
// Alternative: install the annotations yourself and pass --annotsv_dir (recommended on locked-down clusters).
process ANNOTSV_INSTALL {
    label 'process_single'
    storeDir "${params.annotsv_cache}"

    container "${ params.container_annotsv }"

    output:
    path "AnnotSV_annotations", emit: annotations

    script:
    """
    mkdir -p work_install && cd work_install
    if command -v INSTALL_annotations.sh >/dev/null 2>&1; then
        INSTALL_annotations.sh
    else
        echo "INSTALL_annotations.sh not found in the AnnotSV container." >&2
        echo "Install the annotations manually (AnnotSV repo: make PREFIX=. install-human-annotation)" >&2
        echo "and pass the folder with --annotsv_dir" >&2
        exit 1
    fi
    cd ..
    ann=\$(find work_install -type d -name Annotations_Human | head -n1)
    [ -n "\$ann" ] || { echo "Annotations_Human not found after installation" >&2; exit 1; }
    mkdir -p AnnotSV_annotations
    mv "\$(dirname \$ann)"/* AnnotSV_annotations/
    """
}
