version 1.0

import "../verification/VerifyTasks.wdl" as VerifyTasks

workflow Verifysnm3C {

    input {
        File test_mapping_summary
        File truth_mapping_summary

        Array[File] test_name_sorted_bam_array
        Array[File] truth_name_sorted_bam_array



        Array[File] test_all_reads_3C_contacts_array
        Array[File] truth_all_reads_3C_contacts_array

        Array[File] test_cz_array
        Array[File] truth_cz_array

        File test_cz_reference_metadata
        File truth_cz_reference_metadata

        # the reference .cz the pipeline encoded against. mc_cov .cz files hold
        # no coordinates, so the decode-on-mismatch diagnostic below needs it to
        # turn either file back into ALLC
        File reference_cz

        # cytozip image, used to read .cz headers and decode files when a
        # byte-comparison fails
        String cytozip_docker

        Boolean? done
    }

    call VerifyTasks.CompareCompressedTextFiles as CompareMappingSummaryMetrics {
        input:
            test_zip  = test_mapping_summary,
            truth_zip = truth_mapping_summary
    }

    scatter (idx in range(length(truth_name_sorted_bam_array))){
        call VerifyTasks.CompareBams as CompareBams {
            input:
                test_bam   = test_name_sorted_bam_array[idx],
                truth_bam  = truth_name_sorted_bam_array[idx],
                lenient_header = true
        }
   }


scatter (idx in range(length(truth_all_reads_3C_contacts_array))){
        call VerifyTasks.CompareCompressedTextFiles as Compare_all_reads_3C_contacts_array {
            input:
                test_zip   = test_all_reads_3C_contacts_array[idx],
                truth_zip  = truth_all_reads_3C_contacts_array[idx]
        }
    }

    output {
        Boolean done = true
    }

    scatter (idx in range(length(truth_cz_array))){
        call CompareCzFiles {
            input:
                test_cz  = test_cz_array[idx],
                truth_cz = truth_cz_array[idx],
                reference_cz = reference_cz,
                docker   = cytozip_docker
        }
    }

    call CompareReferenceMetadata {
        input:
            test_metadata  = test_cz_reference_metadata,
            truth_metadata = truth_cz_reference_metadata,
            docker         = cytozip_docker
    }

}

# Compares what cz_reference_metadata asserts about the reference -- the
# identity fields and the per-chromosome cytosine counts -- rather than the file
# as a whole, which is why this does not use VerifyTasks.CompareTextFiles.
# Dropped from both sides: the explanatory prose, pipeline_version and
# cytozip_version. Those move for reasons that say nothing about which reference
# was used, and a comparison that fails on an ordinary version bump teaches
# people to reseed truth without reading the diff -- the habit this output
# exists to discourage. A cytozip upgrade already reports through the .cz
# version stamp above, so leaving it out here avoids reporting it twice.
task CompareReferenceMetadata {

    input {
        File test_metadata
        File truth_metadata
        String docker
    }

    command <<<
        set -euo pipefail

        facts() {  # <metadata file> <output file>
            awk '/^#/           {next}
                 /^[[:space:]]*$/ {next}
                 $1=="pipeline_version" {next}
                 $1=="cytozip_version"  {next}
                                   {print}' "$1" > "$2"
            [ -s "$2" ]
        }

        if ! facts ~{test_metadata} test.facts; then
            echo "Comparison failed: the test cz_reference_metadata records no fields."
            exit 1
        fi
        if ! facts ~{truth_metadata} truth.facts; then
            echo "Comparison failed: the truth cz_reference_metadata records no fields."
            exit 1
        fi

        if diff -u truth.facts test.facts > metadata.diff; then
            echo "Comparison succeeded: cz_reference_metadata names the same reference."
            exit 0
        fi

        echo "Comparison failed: cz_reference_metadata differs."
        echo "    The .cz outputs cannot be read without the reference these fields"
        echo "    name, so a difference here means this run encoded against a"
        echo "    different reference than truth did, or against the same reference"
        echo "    rebuilt. Check published_uri and reference_md5 first; a change in"
        echo "    the per-chromosome counts means the cytosines themselves moved."
        echo
        sed 's/^/    /' metadata.diff
        exit 1
    >>>

    runtime {
        docker: docker
        disks: "local-disk 20 HDD"
        cpu: 1
        memory: "2 GiB"
        preemptible: 3
    }

    output {
        String done = read_string(stdout())
    }
}

# Byte-compares a per-cell .cz file against truth. The .cz format is
# byte-reproducible for a given cytozip version, so an exact comparison is the
# right default. A cytozip upgrade changes a few header bytes (the embedded
# format version) while leaving the data untouched, which would otherwise look
# like an unexplained failure -- so on mismatch this decodes both files back to
# ALLC and reports whether the data actually changed or only the version stamp.
task CompareCzFiles {

    input {
        File test_cz
        File truth_cz
        File reference_cz
        String docker
    }

    # kept as one expression: a private declaration that references another
    # private declaration is not reliably in scope when Cromwell evaluates the
    # runtime block, and fails with "No suitable input for 'file_size'"
    Int disk_size = ceil((size(test_cz, "GiB") + size(truth_cz, "GiB")) * 10 + size(reference_cz, "GiB") * 3) + 20

    command <<<
        set -uo pipefail

        if cmp -s ~{test_cz} ~{truth_cz}; then
            echo "Comparison succeeded: .cz files are byte-identical."
            exit 0
        fi

        echo "Comparison failed: .cz files differ."

        field_of() {
            czip header -I "$1" 2>/dev/null | awk -v k="$2" '$1==k{print $3}'
        }
        tv=$(field_of ~{test_cz} version);  rv=$(field_of ~{truth_cz} version)
        # in mc_cov mode the .cz header records the reference it was encoded
        # against, which snm3C stamps as the reference_cz_uri the run declared,
        # so the bytes differ if the two runs were pointed at different
        # published references. Truth seeded before pipeline 5.0.0 instead holds
        # a filesystem path, which differs from every URI and so always reports.
        tg=$(field_of ~{test_cz} message);  rg=$(field_of ~{truth_cz} message)
        echo "    cytozip format version -- test: ${tv:-unknown}  truth: ${rv:-unknown}"
        if [ "$tg" != "$rg" ]; then
            echo "    reference in header -- test: ${tg:-unknown}  truth: ${rg:-unknown}"
        fi

        # Decode both back to plain ALLC so the data can be compared
        # independently of the container's version stamp. A failed decode has to
        # stop the diagnosis here: this task runs without `set -e`, so an error
        # from czip would otherwise fall through to the redirections below, leave
        # two empty .tsv files, and compare them equal -- reporting DATA IS
        # IDENTICAL about a pair that was never read. Each step is checked, and a
        # decode that produces no rows counts as a failure.
        decode() {  # <input .cz> <output .tsv>
            czip to_bgzip -I "$1" -O "$2.gz" -r ~{reference_cz} --cov_col cov --allc_format > /dev/null 2>&1 \
                && gzip -dc "$2.gz" > "$2" 2>/dev/null \
                && [ -s "$2" ]
        }
        if ! decode ~{test_cz} test.allc.tsv; then
            echo "    --> COULD NOT DECODE the test .cz against this reference; no data"
            echo "        comparison was made. Check that reference_cz is the one these"
            echo "        files were encoded against (czip header -I <file>.cz)."
            exit 1
        fi
        if ! decode ~{truth_cz} truth.allc.tsv; then
            echo "    --> COULD NOT DECODE the truth .cz against this reference; no data"
            echo "        comparison was made. Truth may have been seeded against a"
            echo "        different reference than this run used."
            exit 1
        fi

        # A differing header reference outranks a version bump: both files were
        # decoded with the one reference_cz given to this task, so when their
        # headers name different references an identical decode shows only that
        # the stored mc/cov rows agree, not that the two references place those
        # rows at the same coordinates.
        if cmp -s test.allc.tsv truth.allc.tsv; then
            if [ "$tg" != "$rg" ]; then
                echo "    --> INCONCLUSIVE. The decoded records match, but the two files name"
                echo "        different references in their headers and both were decoded with"
                echo "        the single reference_cz given to this task. That shows the stored"
                echo "        mc/cov rows agree; it does not show that the two references put"
                echo "        those rows at the same coordinates, so it does not establish that"
                echo "        the reference change is harmless. Compare the references"
                echo "        themselves -- their md5s, as recorded in cz_reference_metadata,"
                echo "        or failing that czip summary on each -- before re-seeding truth."
                if [ "${tv:-x}" != "${rv:-y}" ]; then
                    echo "        The cytozip format version also changed (${rv} -> ${tv})."
                fi
            elif [ "${tv:-x}" != "${rv:-y}" ]; then
                echo "    --> DATA IS IDENTICAL; only the embedded version stamp changed (${rv} -> ${tv})."
                echo "        This is an expected cytozip version bump. Re-seed truth with a"
                echo "        workflow_dispatch run using updateTruth: true."
            else
                echo "    --> DATA IS IDENTICAL but the bytes differ at the same format version"
                echo "        and the same reference. This is unexpected; the .cz encoding may"
                echo "        have changed."
            fi
        else
            echo "    --> DATA DIFFERS. This is a real regression, not a version bump."
            echo "        First differing ALLC records:"
            diff truth.allc.tsv test.allc.tsv | head -10 | sed 's/^/        /'
        fi
        exit 1
    >>>

    runtime {
        docker: docker
        disks: "local-disk " + disk_size + " HDD"
        cpu: 1
        memory: "4 GiB"
        preemptible: 3
    }

    output {
        String done = read_string(stdout())
    }
}
