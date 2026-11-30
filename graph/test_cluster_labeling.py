import json
import os
import unittest
from types import SimpleNamespace
from unittest.mock import Mock, patch

from .cluster_labeling import _stable_hash, label_clusters_with_llm


def summary(sets, genes):
    return {"size": 3, "top_gene_sets": sets, "top_genes": genes}


class ClusterLabelingTests(unittest.TestCase):
    def setUp(self):
        self.environment = patch.dict(os.environ, {"GEMINI_API_KEY": "test-key"})
        self.environment.start()
        self.addCleanup(self.environment.stop)
        self.client_patch = patch("graph.cluster_labeling.genai.Client")
        self.client = self.client_patch.start().return_value
        self.addCleanup(self.client_patch.stop)
        self.generate = self.client.models.generate_content

    def respond(self, mapping):
        self.generate.return_value = SimpleNamespace(text=json.dumps(mapping))

    def test_simulated_and_empty_inputs_skip_llm(self):
        summaries = {
            0: summary(["S1", "S2", "S3"], ["G1", "G2", "G3"]),
            1: summary(["Set_1", "GeneSet2"], ["Gene_1", "Gene2"]),
            2: summary([], []),
        }
        self.assertEqual(label_clusters_with_llm(summaries), {
            0: "Cluster 1", 1: "Cluster 2", 2: "Cluster 3",
        })
        self.generate.assert_not_called()
        self.assertEqual(label_clusters_with_llm({}), {})

    def test_mixed_data_preserves_supported_labels_and_blocks_placeholder_guesses(self):
        summaries = {
            0: summary(["S1"], ["G1"]),
            1: summary(["HALLMARK_INTERFERON_GAMMA_RESPONSE"], ["STAT1", "IRF1"]),
        }
        self.respond({"0": "Biological Signaling Pathway", "1": "Interferon response", "99": "Extra"})
        self.assertEqual(label_clusters_with_llm(summaries), {
            0: "Cluster 1", 1: "Interferon response",
        })
        sent = self.generate.call_args.kwargs
        items = json.loads(sent["contents"].split("Input clusters JSON:\n")[1])
        self.assertEqual([item["clusterID"] for item in items], [1])
        self.assertEqual(items[0]["fallback_name"], "Cluster 2")

    def test_real_genes_can_support_labels_even_with_placeholder_set_names(self):
        self.respond({"0": "Interferon response"})
        self.assertEqual(label_clusters_with_llm({
            0: summary(["S1"], ["STAT1", "IRF1"]),
        }), {0: "Interferon response"})
        self.generate.assert_called_once()

    def test_uncertain_label_uses_exact_fallback_despite_word_limit(self):
        self.respond({"0": "Cluster 1"})
        self.assertEqual(label_clusters_with_llm({
            0: summary(["opaque-custom-name"], ["opaque-gene"]),
        }, max_name_words=1), {0: "Cluster 1"})
        instructions = self.generate.call_args.kwargs["config"].system_instruction
        self.assertIn("insufficient, ambiguous, conflicting, or uncertain", instructions)
        self.assertIn("return the supplied fallback_name exactly", instructions)

    def test_missing_blank_and_invalid_labels_use_fallback(self):
        summaries = {cid: summary(["custom-name"], []) for cid in range(4)}
        self.respond({"0": "  ", "1": None, "2": ["invented"]})
        self.assertEqual(label_clusters_with_llm(summaries), {
            cid: f"Cluster {cid + 1}" for cid in range(4)
        })

    def test_api_failure_and_missing_key_use_fallback_without_caching(self):
        summaries = {0: summary(["HALLMARK_APOPTOSIS"], ["BAX"])}
        cache = Mock()
        cache.get.return_value = None
        self.generate.side_effect = RuntimeError("unavailable")
        self.assertEqual(label_clusters_with_llm(summaries, cache_obj=cache), {0: "Cluster 1"})
        cache.set.assert_not_called()
        self.generate.reset_mock()
        with patch.dict(os.environ, {"GEMINI_API_KEY": ""}):
            self.assertEqual(label_clusters_with_llm(summaries), {0: "Cluster 1"})
        self.generate.assert_not_called()

    def test_old_cached_guesses_are_ignored_and_new_labels_are_cached(self):
        summaries = {0: summary(["opaque-custom-name"], [])}
        old_key = f"cluster_names:{_stable_hash(summaries)}:None:5"
        cache_entries = {old_key: json.dumps({"0": "Biological Signaling Pathway"})}
        cache = Mock()
        cache.get.side_effect = cache_entries.get
        cache.set.side_effect = lambda key, value, timeout: cache_entries.update({key: value})
        self.respond({"0": "Cluster 1"})
        for _ in range(2):
            self.assertEqual(label_clusters_with_llm(summaries, cache_obj=cache), {0: "Cluster 1"})
        self.generate.assert_called_once()
        cache.set.assert_called_once()
        self.assertTrue(cache.get.call_args.args[0].startswith("cluster_names:v2:"))

    def test_json_repair_keeps_naming_policy(self):
        self.generate.side_effect = [
            SimpleNamespace(text="invalid JSON"),
            SimpleNamespace(text='{"0": "Cluster 1"}'),
        ]
        self.assertEqual(label_clusters_with_llm({
            0: summary(["opaque-custom-name"], []),
        }), {0: "Cluster 1"})
        self.assertEqual(
            self.generate.call_args_list[0].kwargs["config"].system_instruction,
            self.generate.call_args_list[1].kwargs["config"].system_instruction,
        )
