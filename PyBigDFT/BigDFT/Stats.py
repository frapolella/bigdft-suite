"""A module to describe information coming from ensemble averaging

"""


class Population():
    max_moments = 2

    @classmethod
    def load(cls, filename):
        from numpy import load
        pop_dict = load(filename)
        items = pop_dict.item()
        pop = cls(labels=items['feature_labels'])
        for d, w, l in zip(items['datas'], items['weights'],
                           items['sample_labels']):
            pop.append(d, weight=w, label=l)
        return pop

    def __init__(self, labels=None):
        self.cumsums = None
        self.datas = []
        self.sample_labels = []
        self.feature_labels = labels
        self.weights = []

    def append(self, data, weight=1.0, label=None):
        """
        Insert new data to the population.

        Args:
            data (array-like, pandas.DataFrame, dict): the data to append.
                In case of a dictionary, the data is internally converted into
                a dataframe.
            weight (float): the weight that the sample has in the population
            label (str): the label of the sample
        """
        from pandas import DataFrame
        if isinstance(data, dict):
            data_ = DataFrame(data)
            if self.feature_labels is None:
                self.feature_labels = data_.columns
        else:
            data_ = data
            if self.feature_labels is None:
                self.feature_labels = [str(i) for i in range(len(data))]

        sums = [weight*data_, weight*data_**2, weight]
        self.weights.append(weight)
        if self.cumsums is None:
            self.cumsums = sums
        else:
            for isum in range(self.max_moments+1):
                self.cumsums[isum] += sums[isum]
        self.datas.append(data_)
        self.sample_labels.append(
            str(len(self.datas)-1) if label is None else label)

    def to_dataframe(self, sample_labels=None, feature_labels=None):
        """
        Convert the population into a pandas dataframe

        Args:
            sample_labels (list): overrides the sample labels
            feature_labels (list): overrides the feature labels

        Returns:
            pandas.Dataframe: the dataframe of the population
        """
        import pandas as pd
        if sample_labels is None:
            sample_labels = self.sample_labels
        if feature_labels is None:
            feature_labels = self.feature_labels
        dd = {sample: data for sample, data in zip(sample_labels, self.datas)}
        return pd.DataFrame.from_dict(dd, orient='index',
                                      columns=feature_labels)

    def to_dict(self):
        """
        Convert the population to a dictionary
        """
        return {att: getattr(self, att)
                for att in ['datas', 'feature_labels', 'sample_labels',
                            'weights']}

    def to_file(self, filename):
        """
        Dump the populations to a numpy file.

        Args:
            filename (str): the file for the dumping
        """
        from numpy import save
        pop_dict = self.to_dict()
        save(filename, pop_dict)

    @property
    def full_weight(self):
        return self.cumsums[self.max_moments]

    @property
    def mean(self):
        return self.cumsums[0]/self.full_weight

    @property
    def std(self):
        from numpy import sqrt, abs  # to avoid rundoff problems
        return sqrt(abs(self.cumsums[1]/self.full_weight-self.mean**2)) if len(
                    self.datas) > 1 else 0.0


def concatenate_populations(populations, extra_labels={}):
    """
    Write a file containing the set of the populations we want to serialized

    Args:
         populations (dict): dictionary of the populations, labeled by the key
         extra_labels (dict): dictionary of the feature_labels
             and sample_labels of the populations
    Returns:
         pandas.Dataframe: the concatenated populations
    """
    from pandas import concat
    dfs = []
    for label, pop in populations.items():
        extra_lb = extra_labels.get(label, {})
        df = pop.to_dataframe(**extra_lb)
        df['label'] = label
        dfs.append(df)
    return concat(dfs)


def dump_populations(populations):
    """
    Dump a dictionary of populations in a archive

    Args:
         populations(dict): the dictionary of the populations

    Returns:
         set: the set of filenames (extension '.npy')
             which have been produced
    """
    files = []
    for label, pop in populations.items():
        filename = str(label) + '.npy'
        pop.to_file(filename)
        files.append(filename)
    return files


class CData():
    """
    A class that facilitates the calls to data clustering algorithms.

    Args:
        datas (array-like): the data samples to perform the clustering to
    """
    def __init__(self, datas):
        self.datas = datas

    @property
    def lookup_nonnan(self):
        from numpy import isnan, where
        return where([not isnan(d) for d in self.datas[0]])

    @property
    def scaled_data(self):
        if not hasattr(self, '_scaled_data'):
            from sklearn.preprocessing import MinMaxScaler
            mms = MinMaxScaler()
            arr = self.datas.copy()
            mms.fit(arr)
            self._scaled_data = mms.transform(arr)
        return self._scaled_data

    def cluster_data(self, n_clusters):
        from sklearn.cluster import KMeans
        from sklearn.metrics import silhouette_samples, silhouette_score
        km = KMeans(n_clusters=n_clusters)
        km = km.fit(self.scaled_data)
        self.n_clusters = n_clusters
        self.cluster_labels = km.fit_predict(self.scaled_data)
        # Labeling the clusters
        self.cluster_centers = km.cluster_centers_
        # total distances of the clusters
        self.squared_distances = km.inertia_
        if self.n_clusters >= 2:
            # silhouette method (valid if nclusters >= 2)
            self.silhouette_avg = silhouette_score(self.scaled_data,
                                                   self.cluster_labels)
            # Compute the silhouette scores for each sample
            self.silhouette_values = silhouette_samples(self.scaled_data,
                                                        self.cluster_labels)
        return km

    def silhouette_plot(self, ax1=None):
        import numpy as np
        import matplotlib.cm as cm
        import matplotlib.pyplot as plt
        if ax1 is None:
            ax1 = plt.axes()
        # The 1st subplot is the silhouette plot
        # The silhouette coefficient can range from -1, 1
        ax1.set_xlim([-1, 1])
        # The (n_clusters+1)*10 is for inserting blank space between silhouette
        # plots of individual clusters, to demarcate them clearly.
        ax1.set_ylim([0, len(self.scaled_data) + (self.n_clusters + 1) * 10])
        y_lower = 10
        for i in range(self.n_clusters):
            # Aggregate the silhouette scores for samples belonging to
            # cluster i, and sort them
            ith_cluster_silhouette_values = \
                self.silhouette_values[self.cluster_labels == i]

            ith_cluster_silhouette_values.sort()

            size_cluster_i = ith_cluster_silhouette_values.shape[0]
            y_upper = y_lower + size_cluster_i

            color = cm.nipy_spectral(float(i) / self.n_clusters)
            ax1.fill_betweenx(np.arange(y_lower, y_upper),
                              0, ith_cluster_silhouette_values,
                              facecolor=color, edgecolor=color, alpha=0.7)

            # Label the silhouette plots with cluster numbers at the middle
            ax1.text(-0.05, y_lower + 0.5 * size_cluster_i, str(i))

            # Compute the new y_lower for next plot
            y_lower = y_upper + 10  # 10 for the 0 samples

        ax1.set_title("The silhouette plot for the various clusters.")
        ax1.set_xlabel("The silhouette coefficient values")
        ax1.set_ylabel("Cluster label")

        # The vertical line for average silhouette score of all the values
        ax1.axvline(x=self.silhouette_avg, color="red", linestyle="--")

        ax1.set_yticks([])  # Clear the yaxis labels / ticks
        ax1.set_xticks([-0.1, 0, 0.2, 0.4, 0.6, 0.8, 1])
        return ax1

    # 2nd Plot showing the actual clusters formed
    def plot_clusters(self, feature_one=None, feature_two=None, axis=None):
        import matplotlib.cm as cm
        import matplotlib.pyplot as plt
        if axis is None:
            axis = plt.axes()
        one = list(self.datas.columns).index(feature_one)
        two = list(self.datas.columns).index(feature_one)
        name_one = str(feature_one)
        name_two = str(feature_two)
        # name_one, one, name_two, two = self.largest_features_ids(feature_one,
        #                                                          feature_two)
        colors = cm.nipy_spectral(
                    self.cluster_labels.astype(float) / self.n_clusters)
        axis.scatter(self.scaled_data[:, one], self._scaled_data[:, two],
                     marker='.', s=30, lw=0, alpha=0.7, c=colors,
                     edgecolor='k')
        # Draw white circles at cluster centers
        axis.scatter(self.cluster_centers[:, one],
                     self.cluster_centers[:, two], marker='o', c="white",
                     alpha=1, s=200, edgecolor='k')
        for i, c in enumerate(self.cluster_centers):
            axis.scatter(c[one], c[two], marker='$%d$' % i, alpha=1, s=50,
                         edgecolor='k')
        axis.set_title("The visualization of the clustered data.")
        axis.set_xlabel("Feature space for "+name_one)
        axis.set_ylabel("Feature space for "+name_two)
        return axis

    def plot_cluster_info(self, feature_one=None, feature_two=None):
        import matplotlib.pyplot as plt
        # Create a subplot with 1 row and 2 columns
        fig, (ax1, ax2) = plt.subplots(1, 2)
        fig.set_size_inches(18, 7)
        if self.n_clusters >= 2:
            self.silhouette_plot(ax1)
        self.plot_clusters(feature_one, feature_two, ax2)
        return plt

    def largest_features_ids(self, feature_one, feature_two):
        # name_one, name_two = self.get_largest_variances_names()
        if feature_one is not None:
            name_one = feature_one
        if feature_two is not None:
            name_two = feature_two
        labels = [self.feature_labels[i] for i, t in enumerate(
                                                   self.lookup_nonnan[0]) if t]
        one = labels.index(name_one)
        two = labels.index(name_two)
        return [name_one, one, name_two, two]

    def get_largest_variances_names(self):
        import numpy as np
        ordered_variances = np.argsort(self.std).tolist()
        ordered_variances.reverse()
        name_one = None
        name_two = None
        for iname in ordered_variances:
            if np.isnan(self.mean[iname]):
                continue
            if name_one is None:
                name_one = self.feature_labels[iname]
                continue
            if name_two is None:
                name_two = self.feature_labels[iname]
                break
        return name_one, name_two
